//! `.fai` (+ `.gzi` for BGZF) indexes: reading, building, random access.
//!
//! The files are samtools' own, so an index made by `samtools faidx`,
//! `mmft faidx` or [`build`] + [`write_fai`] works for all of them. Regions
//! are read with an [`Indexed`] file and a [`Fetcher`] per thread.
//!
//! ```
//! use mmft::io::fai;
//!
//! # let dir = std::env::temp_dir().join(format!("mmft-doc-fai-{}", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! let fa = dir.join("g.fa");
//! std::fs::write(&fa, ">chr1\nACGTACGTAC\nGGGGCCCCTT\nA\n>chr2\nTTTT\n")?;
//!
//! // index it once
//! let entries = fai::build(&fa, 1)?;
//! fai::write_fai(&mut std::fs::File::create(fai::fai_path(&fa))?, &entries)?;
//!
//! // then read any region without reading the rest
//! let idx = mmft::Indexed::open(&fa)?.expect("no fresh index");
//! let chr1 = idx.entry(b"chr1").unwrap();
//! assert_eq!(chr1.len, 21);
//! let mut bases = Vec::new();
//! idx.fetcher()?.fetch(chr1, 8, 14, &mut bases)?; // 0-based, half-open
//! assert_eq!(bases, b"ACGGGG"); // across a line break
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok::<(), anyhow::Error>(())
//! ```

use super::bgzf::{self, RandomReader};
use super::fasta::{id_of, Format};
use super::input::{self, Compression};
use super::scan;
use crate::{seq, util};
use anyhow::{bail, Context, Result};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// One line of a `.fai`: a sequence and its layout in the file.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Entry {
    /// the sequence ID
    pub name: Vec<u8>,
    /// bases
    pub len: u64,
    /// (uncompressed) byte offset of its first base
    pub offset: u64,
    /// bases per line
    pub line_bases: u64,
    /// bytes per line, line ending included
    pub line_width: u64,
}

/// A whole `.fai`.
pub struct Fai {
    /// entries in file order
    pub entries: Vec<Entry>,
    /// position in `entries` by name
    pub by_name: HashMap<Vec<u8>, usize>,
}

impl Fai {
    /// Position in `entries` of sequence `name`.
    pub fn get(&self, name: &[u8]) -> Option<usize> {
        self.by_name.get(name).copied()
    }
}

/// Where the `.fai` of `fasta` lives: `fasta` + `.fai`, as for samtools.
pub fn fai_path(fasta: impl AsRef<Path>) -> PathBuf {
    let fasta = fasta.as_ref();
    let mut s = fasta.as_os_str().to_owned();
    s.push(".fai");
    PathBuf::from(s)
}

/// Where the `.gzi` of a BGZF `fasta` lives: `fasta` + `.gzi`.
pub fn gzi_path(fasta: impl AsRef<Path>) -> PathBuf {
    let fasta = fasta.as_ref();
    let mut s = fasta.as_os_str().to_owned();
    s.push(".gzi");
    PathBuf::from(s)
}

/// True if `index` exists and is at least as new as `fasta`.
fn fresh(fasta: &Path, index: &Path) -> bool {
    let (Ok(f), Ok(i)) = (std::fs::metadata(fasta), std::fs::metadata(index)) else {
        return false;
    };
    match (f.modified(), i.modified()) {
        (Ok(fm), Ok(im)) => im >= fm,
        _ => false,
    }
}

/// Reads a `.fai` (five columns). A FASTQ index (six) is an error.
pub fn read_fai(path: impl AsRef<Path>) -> Result<Fai> {
    let path = path.as_ref();
    let f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let mut entries = Vec::new();
    let mut by_name = HashMap::new();
    for (i, line) in BufReader::new(f).split(b'\n').enumerate() {
        let line = line?;
        if line.is_empty() {
            continue;
        }
        let cols: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
        if cols.len() != 5 {
            bail!(
                "{}:{}: expected 5 columns (FASTQ indexes are not supported)",
                path.display(),
                i + 1
            );
        }
        let num = |c: &[u8]| -> Result<u64> {
            std::str::from_utf8(c)
                .ok()
                .and_then(|s| s.trim().parse().ok())
                .with_context(|| format!("{}:{}: bad number", path.display(), i + 1))
        };
        let e = Entry {
            name: cols[0].to_vec(),
            len: num(cols[1])?,
            offset: num(cols[2])?,
            line_bases: num(cols[3])?,
            line_width: num(cols[4])?,
        };
        by_name.insert(e.name.clone(), entries.len());
        entries.push(e);
    }
    Ok(Fai { entries, by_name })
}

/// What `fasta`'s `.fai` is.
enum FaiState {
    Fresh(Fai),
    Missing,
    /// a FASTQ index (`samtools fqidx`, 6 columns): no use here
    Fastq,
    /// older than the FASTA
    Stale,
}

fn fai_state(fasta: &Path) -> Result<FaiState> {
    let p = fai_path(fasta);
    if !p.exists() {
        return Ok(FaiState::Missing);
    }
    let mut first = String::new();
    BufReader::new(File::open(&p)?).read_line(&mut first)?;
    if first.trim_end().split('\t').count() == 6 {
        return Ok(FaiState::Fastq);
    }
    if !fresh(fasta, &p) {
        return Ok(FaiState::Stale);
    }
    Ok(FaiState::Fresh(read_fai(&p)?))
}

/// The `.fai` for `fasta`, if present and not older than it. An older one
/// is ignored with a warning on stderr; a FASTQ index gives None.
pub fn load_if_fresh(fasta: impl AsRef<Path>) -> Result<Option<Fai>> {
    let fasta = fasta.as_ref();
    match fai_state(fasta)? {
        FaiState::Fresh(fai) => Ok(Some(fai)),
        FaiState::Stale => {
            eprintln!(
                "mmft: warning: ignoring {} (older than the FASTA); rebuild with `mmft faidx`",
                fai_path(fasta).display()
            );
            Ok(None)
        }
        FaiState::Missing | FaiState::Fastq => Ok(None),
    }
}

/// A region's parts as written, before its name is looked up: `whole` is
/// the whole text when that could be a sequence name too (`chrUn:1-5`
/// could be one).
#[doc(hidden)]
pub struct RegionParts<'a> {
    pub name: &'a str,
    pub whole: Option<&'a str>,
    pub range: Option<&'a str>,
}

/// Could `r` be meant as a range (digits, commas, k/m/g, '-')?
fn looks_like_range(r: &str) -> bool {
    r.chars().any(|c| c.is_ascii_digit())
        && r.chars().all(|c| {
            c.is_ascii_digit()
                || matches!(c, ',' | '_' | '-' | '.' | 'k' | 'K' | 'm' | 'M' | 'g' | 'G')
        })
}

/// Splits NAME | NAME:RANGE | {NAME} | {NAME}:RANGE (for names that
/// contain ':'), as [`Indexed::region`] and `mmft extract` read regions.
#[doc(hidden)]
pub fn split_region(s: &str) -> Result<RegionParts<'_>> {
    let s = s.trim();
    if s.is_empty() {
        bail!("empty region");
    }
    if let Some(rest) = s.strip_prefix('{') {
        let Some((name, after)) = rest.split_once('}') else {
            bail!("region '{s}': missing '}}'");
        };
        if after.is_empty() {
            return Ok(RegionParts {
                name,
                whole: None,
                range: None,
            });
        }
        let Some(range) = after.strip_prefix(':') else {
            bail!("region '{s}': expected {{NAME}} or {{NAME}}:START-END");
        };
        return Ok(RegionParts {
            name,
            whole: None,
            range: Some(range),
        });
    }
    if let Some((name, range)) = s.rsplit_once(':') {
        if !name.is_empty() && looks_like_range(range) {
            return Ok(RegionParts {
                name,
                whole: Some(s),
                range: Some(range),
            });
        }
    }
    Ok(RegionParts {
        name: s,
        whole: None,
        range: None,
    })
}

/// The error for a region that names two sequences: `chrUn:1-5` when both
/// `chrUn` and `chrUn:1-5` exist.
#[doc(hidden)]
pub fn ambiguous_region(name: &str, whole: &str, range: &str) -> anyhow::Error {
    anyhow::anyhow!(
        "region '{whole}' is ambiguous: sequences '{name}' and '{whole}' both exist; write {{{name}}}:{range} or {{{whole}}}"
    )
}

/// A FASTA file with a usable index, for random access. It can be shared
/// between threads, each reading through its own [`Fetcher`]. See the
/// [module docs](self) for an example.
pub struct Indexed {
    /// the index
    pub fai: Fai,
    path: PathBuf,
    kind: Kind,
}

enum Kind {
    /// plain FASTA: regions are copied straight out of a shared mapping
    Plain(Option<Arc<memmap2::Mmap>>),
    /// BGZF: each fetcher seeks through the blocks with the `.gzi`
    Bgzf(Arc<Vec<(u64, u64)>>),
}

/// Reads regions of an [`Indexed`] file; one per thread.
pub struct Fetcher(Fetch);

enum Fetch {
    Plain(Option<Arc<memmap2::Mmap>>),
    Bgzf(RandomReader, Vec<u8>),
}

impl Indexed {
    /// True if reads go through BGZF blocks (each random read inflates a
    /// whole 64 KiB block), false for plain files (exact reads).
    pub fn is_bgzf(&self) -> bool {
        matches!(self.kind, Kind::Bgzf(_))
    }

    /// Opens `fasta` with its index, if a usable one exists: a `.fai` no
    /// older than the file, for plain FASTA or BGZF. None otherwise, and
    /// for plain gzip, zstd or GenBank/EMBL, which can't be indexed
    /// ([`Indexed::require`] says which instead). BGZF uses its `.gzi` if
    /// fresh, or else lists the blocks itself (fast; nothing is inflated).
    pub fn open(fasta: impl AsRef<Path>) -> Result<Option<Indexed>> {
        let fasta = fasta.as_ref();
        let comp = input::file_compression(fasta)?;
        if matches!(comp, Compression::Gzip | Compression::Zstd) {
            return Ok(None);
        }
        let Some(fai) = load_if_fresh(fasta)? else {
            return Ok(None);
        };
        Self::with_fai(fasta, comp, fai)
    }

    /// [`Indexed::open`], but an error saying why there's no usable index
    /// instead of None: no `.fai`, one older than the file, or a file that
    /// can't be read at random (plain gzip, zstd, GenBank/EMBL), with what
    /// to do about it.
    ///
    /// ```no_run
    /// let idx = mmft::Indexed::require("genome.fa.gz")?;
    /// // Error: genome.fa.gz has no index (genome.fa.gz.fai); make one with
    /// // `mmft faidx genome.fa.gz`, or use Indexed::open_or_build
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn require(fasta: impl AsRef<Path>) -> Result<Indexed> {
        let fasta = fasta.as_ref();
        let comp = input::file_compression(fasta)
            .with_context(|| format!("cannot open {}", fasta.display()))?;
        let what = match comp {
            Compression::Gzip => Some("plain gzip, not BGZF"),
            Compression::Zstd => Some("zstd"),
            _ => None,
        };
        if let Some(what) = what {
            bail!(
                "{} is {what}, so it can't be read at random; recompress it with `bgzip`, or `mmft seq -o out.fa.gz {0}`",
                fasta.display()
            );
        }
        let p = fai_path(fasta);
        let fai = match fai_state(fasta)? {
            FaiState::Fresh(fai) => fai,
            FaiState::Missing => bail!(
                "{} has no index ({}); make one with `mmft faidx {0}`, or use Indexed::open_or_build",
                fasta.display(),
                p.display()
            ),
            FaiState::Fastq => bail!(
                "{} indexes FASTQ (samtools fqidx), not FASTA; replace it with `mmft faidx {}`",
                p.display(),
                fasta.display()
            ),
            FaiState::Stale => bail!(
                "{} is older than {}; rebuild it with `mmft faidx {1}`",
                p.display(),
                fasta.display()
            ),
        };
        Self::with_fai(fasta, comp, fai)?.ok_or_else(|| {
            anyhow::anyhow!(
                "{} is GenBank/EMBL, which a .fai can't describe; read it in order with mmft::open",
                fasta.display()
            )
        })
    }

    /// [`Indexed::open`], or, without a usable `.fai`, with an index built
    /// in memory the way `mmft faidx` builds one (a fraction of a second
    /// for a 600 Mb genome), so random access needs no index file and
    /// leaves none behind. None for plain gzip, zstd and GenBank/EMBL, and
    /// for a file samtools couldn't index either (lines of uneven length,
    /// repeated names), which must be read through instead.
    pub fn open_or_build(fasta: impl AsRef<Path>, threads: usize) -> Result<Option<Indexed>> {
        let fasta = fasta.as_ref();
        if let Some(ix) = Self::open(fasta)? {
            return Ok(Some(ix));
        }
        let comp = input::file_compression(fasta)?;
        if matches!(comp, Compression::Gzip | Compression::Zstd) {
            return Ok(None);
        }
        let Ok(entries) = build(fasta, threads) else {
            return Ok(None);
        };
        let by_name = entries
            .iter()
            .enumerate()
            .map(|(i, e)| (e.name.clone(), i))
            .collect();
        // a BGZF file with other gzip members in it reads fine but has no
        // block list: read it instead
        Ok(Self::with_fai(fasta, comp, Fai { entries, by_name }).unwrap_or(None))
    }

    fn with_fai(fasta: &Path, comp: Compression, fai: Fai) -> Result<Option<Indexed>> {
        let kind = match comp {
            Compression::Plain => {
                let f = File::open(fasta)?;
                // Safety: read-only map; as elsewhere, the file is assumed not
                // to be truncated while it is read
                let map = if f.metadata()?.len() > 0 {
                    Some(Arc::new(unsafe { memmap2::Mmap::map(&f)? }))
                } else {
                    None
                };
                let flat = map.as_deref().is_some_and(|m| {
                    let i = m
                        .iter()
                        .position(|b| !b.is_ascii_whitespace())
                        .unwrap_or(m.len());
                    super::flat::sniff(&m[i..]).is_some()
                });
                if flat {
                    // a .fai can't describe a GenBank/EMBL file
                    return Ok(None);
                }
                Kind::Plain(map)
            }
            Compression::Bgzf => {
                let gp = gzi_path(fasta);
                let gzi = if gp.exists() && fresh(fasta, &gp) {
                    bgzf::read_gzi(&gp)?
                } else {
                    // no .gzi: scanning block headers is still far cheaper
                    // than decompressing everything
                    bgzf::scan_blocks(fasta)?
                };
                Kind::Bgzf(Arc::new(gzi))
            }
            Compression::Gzip | Compression::Zstd => unreachable!(),
        };
        Ok(Some(Indexed {
            fai,
            path: fasta.to_path_buf(),
            kind,
        }))
    }

    /// The index entry of sequence `name`.
    pub fn entry(&self, name: &[u8]) -> Option<&Entry> {
        self.fai.get(name).map(|i| &self.fai.entries[i])
    }

    /// The sequence and 0-based, half-open base range of `region`, written
    /// 1-based and inclusive as samtools and `mmft extract` take them:
    /// `chr1` (all of it), `chr1:1001-2000`, `chr1:1001-` or `chr1:1001`
    /// (both to the end, as in samtools), `chr1:-2000`. Positions may have
    /// commas or a k/m/g suffix (`chr1:1.5m-2m`). A name containing `:` is
    /// written `{NAME}` or `{NAME}:1-100`. An end past the sequence is
    /// clipped to it; a start past it, or a name not in the index, is an
    /// error. [`Fetcher::fetch_region`] reads the bases.
    ///
    /// ```
    /// # let dir = std::env::temp_dir().join(format!("mmft-doc-region-{}", std::process::id()));
    /// # std::fs::create_dir_all(&dir)?;
    /// let fa = dir.join("g.fa");
    /// std::fs::write(&fa, ">chr1\nACGTACGTAC\nGGGGCCCCTT\nA\n")?;
    /// let idx = mmft::Indexed::open_or_build(&fa, 1)?.unwrap(); // or require
    /// let (chr1, start, end) = idx.region("chr1:9-14")?;
    /// assert_eq!((chr1.name.as_slice(), start, end), (&b"chr1"[..], 8, 14));
    /// assert_eq!(idx.region("chr1:15-1k")?.1..idx.region("chr1:15-1k")?.2, 14..21);
    ///
    /// let mut bases = Vec::new();
    /// idx.fetcher()?.fetch_region(&idx, "chr1:9-14", &mut bases)?;
    /// assert_eq!(bases, b"ACGGGG");
    /// # std::fs::remove_dir_all(&dir)?;
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn region(&self, region: &str) -> Result<(&Entry, u64, u64)> {
        let p = split_region(region)?;
        let shown = region.trim();
        let whole = p.whole.and_then(|w| self.entry(w.as_bytes()));
        let e = match (whole, self.entry(p.name.as_bytes())) {
            (Some(_), Some(_)) => {
                return Err(ambiguous_region(p.name, shown, p.range.unwrap_or("")))
            }
            (Some(e), None) => return Ok((e, 0, e.len)),
            (None, Some(e)) => e,
            (None, None) => bail!(
                "no sequence '{}' in {}",
                p.name,
                fai_path(&self.path).display()
            ),
        };
        let Some(range) = p.range else {
            return Ok((e, 0, e.len));
        };
        let parsed = if range.contains('-') {
            util::parse_range(range).map(|(a, b)| (a.unwrap_or(1) - 1, b))
        } else {
            match util::parse_pos(range) {
                Ok(0) => Err(anyhow::anyhow!("positions are 1-based")),
                p => p.map(|p| (p - 1, None)),
            }
        };
        let (start, end) = parsed.with_context(|| format!("bad region '{shown}'"))?;
        if start >= e.len {
            bail!(
                "region '{shown}' starts after the end of {} ({} bases)",
                p.name,
                e.len
            );
        }
        Ok((e, start, end.map_or(e.len, |t| t.min(e.len))))
    }

    /// A reader for regions (each thread needs its own).
    pub fn fetcher(&self) -> Result<Fetcher> {
        Ok(Fetcher(match &self.kind {
            Kind::Plain(m) => Fetch::Plain(m.clone()),
            Kind::Bgzf(g) => {
                Fetch::Bgzf(RandomReader::open(&self.path, Arc::clone(g))?, Vec::new())
            }
        }))
    }
}

impl Fetcher {
    /// Appends the bases of `region` of `idx` (whose fetcher this is) to
    /// `out`: [`Indexed::region`], then [`Fetcher::fetch`].
    pub fn fetch_region(&mut self, idx: &Indexed, region: &str, out: &mut Vec<u8>) -> Result<()> {
        let (e, start, end) = idx.region(region)?;
        self.fetch(e, start, end, out)
    }

    /// Appends bases `[start, end)` (0-based, half-open) of sequence `e` to
    /// `out`, bases only (no line breaks or spaces). `end` is clipped to the
    /// sequence, and an error says when the bases aren't where the .fai
    /// puts them (a stale index, or spaces inside lines). For
    /// BGZF, each read inflates the 64 KiB blocks it touches, and the last
    /// is kept, so nearby reads in order are cheap.
    pub fn fetch(&mut self, e: &Entry, start: u64, end: u64, out: &mut Vec<u8>) -> Result<()> {
        let end = end.min(e.len);
        if start >= end {
            return Ok(());
        }
        if e.line_bases == 0 {
            bail!("bad .fai entry for {}", String::from_utf8_lossy(&e.name));
        }
        let at = |p: u64| e.offset + (p / e.line_bases) * e.line_width + p % e.line_bases;
        let (from, to) = (at(start), at(end - 1) + 1);
        let stale = || anyhow::anyhow!("FASTA shorter than its .fai says (stale index?)");
        let raw: &[u8] = match &mut self.0 {
            Fetch::Plain(m) => {
                let m = m.as_deref().ok_or_else(stale)?;
                m.get(from as usize..to as usize).ok_or_else(stale)?
            }
            Fetch::Bgzf(r, raw) => {
                raw.clear();
                r.read_at(from, (to - from) as usize, raw)?;
                raw
            }
        };
        if memchr::memmem::find(raw, b"\n>").is_some() {
            bail!(
                "index points outside sequence {} (stale .fai?)",
                String::from_utf8_lossy(&e.name)
            );
        }
        let had = out.len();
        seq::strip_non_bases(raw, out);
        if (out.len() - had) as u64 != end - start {
            // spaces inside lines (not only at their ends) move the bases
            // away from where the line lengths put them
            out.truncate(had);
            bail!(
                "sequence {}'s lines don't match its .fai (spaces or tabs inside lines?)",
                String::from_utf8_lossy(&e.name)
            );
        }
        Ok(())
    }
}

/// Tracks line layout of one record while building an index.
#[derive(Default)]
struct Lines {
    bases: u64,
    lb: u64,
    lw: u64,
    cur_bytes: u64,
    cur_bases: u64,
    seen_line: bool,
    ended_short: bool,
    blank: bool,
    bad: bool,
}

impl Lines {
    fn end_line(&mut self, has_nl: bool) {
        let (b, w) = (self.cur_bases, self.cur_bytes);
        self.cur_bases = 0;
        self.cur_bytes = 0;
        self.bases += b;
        if !self.seen_line {
            self.seen_line = true;
            self.lb = b;
            self.lw = w;
            if b == 0 {
                self.blank = true;
            }
        } else if b == 0 {
            self.blank = true;
        } else if self.ended_short || self.blank || b > self.lb {
            self.bad = true;
        } else if b < self.lb {
            self.ended_short = true;
        } else if has_nl && w != self.lw {
            self.bad = true;
        }
    }

    /// Replays a record's line summary through the checks.
    fn from_summary(ls: &scan::LineSum) -> Lines {
        let mut l = Lines::default();
        let line = |l: &mut Lines, b: u64, w: u64, nl: bool| {
            l.cur_bases = b;
            l.cur_bytes = w;
            l.end_line(nl);
        };
        if ls.has_nl {
            line(&mut l, ls.head.0, ls.head.1, true);
            for &(b, w, n) in &ls.runs {
                // after a few equal lines the state no longer changes
                for _ in 0..n.min(3) {
                    line(&mut l, b, w, true);
                }
                l.bases += b * n.saturating_sub(3);
            }
        }
        l.cur_bases = ls.frag.0;
        l.cur_bytes = ls.frag.1;
        l.bad |= ls.bad;
        l.finish();
        l
    }

    fn finish(&mut self) {
        if self.cur_bytes > 0 {
            self.end_line(false);
        }
        if self.lb > 0 && self.lw == self.lb {
            // a single line with no newline at EOF
            self.lw = self.lb + 1;
        }
    }
}

/// Builds a `.fai` by reading `fasta` (plain or BGZF; stream offsets are
/// uncompressed offsets, as htslib expects) on `threads` threads; write it
/// with [`write_fai`]. As for samtools, a record whose lines differ in
/// length (other than its last) and a repeated name are errors, and empty
/// sequences are left out.
pub fn build(fasta: impl AsRef<Path>, threads: usize) -> Result<Vec<Entry>> {
    let fasta = fasta.as_ref();
    let threads = crate::util::threads_or_default(threads);
    let comp = input::file_compression(fasta)?;
    if matches!(comp, Compression::Gzip | Compression::Zstd) {
        let what = if comp == Compression::Gzip {
            "plain gzip"
        } else {
            "zstd"
        };
        bail!(
            "{} is {what}, which can't be indexed; recompress with `mmft seq -o out.fa.gz {0}` (BGZF) first",
            fasta.display()
        );
    }
    let mut r = input::open_reader(fasta, threads)?;
    if r.next_header(&mut Vec::new())? == Some(Format::Fastq) {
        bail!("faidx: FASTQ indexes are not supported");
    }
    if r.flat_file().is_some() {
        bail!(
            "{} is GenBank/EMBL, which can't be indexed; convert it first: `mmft seq -o out.fa {0}`",
            fasta.display()
        );
    }
    drop(r);
    let mut entries = Vec::new();
    let mut names = std::collections::HashSet::new();
    let want = scan::Want {
        lines: true,
        ..Default::default()
    };
    scan::records(fasta, threads, want, |rec| {
        let lines = Lines::from_summary(rec.lines);
        let name = id_of(rec.head).to_vec();
        if rec.lines.spaced {
            // samtools indexes these, but its offsets then point at the
            // wrong bases: only spaces at the ends of lines are safe
            bail!(
                "sequence '{}' has spaces or tabs inside its lines, so it can't be indexed; rewrite it first, e.g. `mmft seq -w 80 {} > fixed.fa`",
                String::from_utf8_lossy(&name),
                fasta.display()
            );
        }
        if lines.bad {
            bail!(
                "sequence '{}' has lines of different lengths, so it can't be indexed; rewrap first, e.g. `mmft seq -w 80 {} > fixed.fa`",
                String::from_utf8_lossy(&name),
                fasta.display()
            );
        }
        if !names.insert(name.clone()) {
            bail!(
                "duplicate sequence name '{}'; an index needs unique names (see `mmft dedup -n` or `mmft rename`)",
                String::from_utf8_lossy(&name)
            );
        }
        if lines.bases == 0 {
            // samtools leaves empty sequences out of the index (and rejects
            // a line length of 0), so do the same
            return Ok(());
        }
        entries.push(Entry {
            name,
            len: lines.bases,
            offset: rec.offset,
            line_bases: lines.lb,
            line_width: lines.lw,
        });
        Ok(())
    })?;
    Ok(entries)
}

/// Writes `entries` as a `.fai`.
pub fn write_fai<W: std::io::Write>(w: &mut W, entries: &[Entry]) -> std::io::Result<()> {
    for e in entries {
        w.write_all(&e.name)?;
        writeln!(
            w,
            "\t{}\t{}\t{}\t{}",
            e.len, e.offset, e.line_bases, e.line_width
        )?;
    }
    Ok(())
}
