//! `.fai` (+ `.gzi` for BGZF) indexes: reading, building, random access.

use super::bgzf::{self, RandomReader};
use super::fasta::{id_of, Format};
use super::input::{self, Compression};
use super::scan;
use crate::seq;
use anyhow::{bail, Context, Result};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::sync::Arc;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Entry {
    pub name: Vec<u8>,
    pub len: u64,
    pub offset: u64,
    pub line_bases: u64,
    pub line_width: u64,
}

pub struct Fai {
    pub entries: Vec<Entry>,
    pub by_name: HashMap<Vec<u8>, usize>,
}

impl Fai {
    pub fn get(&self, name: &[u8]) -> Option<usize> {
        self.by_name.get(name).copied()
    }
}

pub fn fai_path(fasta: &Path) -> PathBuf {
    let mut s = fasta.as_os_str().to_owned();
    s.push(".fai");
    PathBuf::from(s)
}

pub fn gzi_path(fasta: &Path) -> PathBuf {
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

pub fn read_fai(path: &Path) -> Result<Fai> {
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

/// The `.fai` for `fasta`, if present and not older than it.
pub fn load_if_fresh(fasta: &Path) -> Result<Option<Fai>> {
    let p = fai_path(fasta);
    if !p.exists() {
        return Ok(None);
    }
    // a FASTQ index (`samtools fqidx`, 6 columns) is no use here: ignore it
    let mut first = String::new();
    BufReader::new(File::open(&p)?).read_line(&mut first)?;
    if first.trim_end().split('\t').count() == 6 {
        return Ok(None);
    }
    if !fresh(fasta, &p) {
        eprintln!(
            "mmft: warning: ignoring {} (older than the FASTA); rebuild with `mmft faidx`",
            p.display()
        );
        return Ok(None);
    }
    Ok(Some(read_fai(&p)?))
}

/// A FASTA file with a usable index, for random access.
pub struct Indexed {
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

/// Reads regions of an `Indexed` file; one per thread.
pub enum Fetcher {
    Plain(Option<Arc<memmap2::Mmap>>, Vec<u8>),
    Bgzf(RandomReader, Vec<u8>),
}

impl Indexed {
    /// True if reads go through BGZF blocks (each random read inflates a
    /// whole 64 KiB block), false for plain files (exact reads).
    pub fn is_bgzf(&self) -> bool {
        matches!(self.kind, Kind::Bgzf(_))
    }

    /// Opens `fasta` with its index, if a usable one exists: `.fai` for plain
    /// FASTA, `.fai` + `.gzi` for BGZF. Plain gzip can't be indexed.
    pub fn open(fasta: &Path) -> Result<Option<Indexed>> {
        let comp = input::file_compression(fasta)?;
        if comp == Compression::Gzip {
            return Ok(None);
        }
        let Some(fai) = load_if_fresh(fasta)? else {
            return Ok(None);
        };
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
            Compression::Gzip => unreachable!(),
        };
        Ok(Some(Indexed {
            fai,
            path: fasta.to_path_buf(),
            kind,
        }))
    }

    /// A reader for regions (each thread needs its own).
    pub fn fetcher(&self) -> Result<Fetcher> {
        Ok(match &self.kind {
            Kind::Plain(m) => Fetcher::Plain(m.clone(), Vec::new()),
            Kind::Bgzf(g) => {
                Fetcher::Bgzf(RandomReader::open(&self.path, Arc::clone(g))?, Vec::new())
            }
        })
    }
}

impl Fetcher {
    /// Appends bases `[start, end)` (0-based) of sequence `e` to `out`.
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
        let raw: &[u8] = match self {
            Fetcher::Plain(m, _) => {
                let m = m.as_deref().ok_or_else(stale)?;
                m.get(from as usize..to as usize).ok_or_else(stale)?
            }
            Fetcher::Bgzf(r, raw) => {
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
        seq::strip_newlines(raw, out);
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
/// uncompressed offsets, as htslib expects).
pub fn build(fasta: &Path, threads: usize) -> Result<Vec<Entry>> {
    if input::file_compression(fasta)? == Compression::Gzip {
        bail!(
            "{} is plain gzip, which can't be indexed; recompress with `zcat {0} | mmft seq -o out.fa.gz` (BGZF) first",
            fasta.display()
        );
    }
    let mut r = input::open_reader(Some(fasta), threads)?;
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
    scan::records(Some(fasta), threads, want, |rec| {
        let lines = Lines::from_summary(rec.lines);
        let name = id_of(rec.head).to_vec();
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
