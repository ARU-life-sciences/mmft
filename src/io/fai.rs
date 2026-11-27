//! `.fai` (+ `.gzi` for BGZF) indexes: reading, building, random access.

use super::bgzf::{self, RandomReader};
use super::fasta::{id_of, Format};
use super::input::{self, Compression};
use crate::seq;
use anyhow::{bail, Context, Result};
use memchr::memchr;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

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

enum Src {
    Plain(BufReader<File>),
    Bgzf(RandomReader),
}

/// Random access to sequences of an indexed FASTA (plain or BGZF).
pub struct Indexed {
    pub fai: Fai,
    src: Src,
    raw: Vec<u8>,
}

impl Indexed {
    /// True if reads go through BGZF blocks (each random read inflates a
    /// whole 64 KiB block), false for plain files (exact reads).
    pub fn is_bgzf(&self) -> bool {
        matches!(self.src, Src::Bgzf(_))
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
        let src = match comp {
            Compression::Plain => Src::Plain(BufReader::with_capacity(1 << 16, File::open(fasta)?)),
            Compression::Bgzf => {
                let gp = gzi_path(fasta);
                let gzi = if gp.exists() && fresh(fasta, &gp) {
                    bgzf::read_gzi(&gp)?
                } else {
                    // no .gzi: scanning block headers is still far cheaper
                    // than decompressing everything
                    bgzf::scan_blocks(fasta)?
                };
                Src::Bgzf(RandomReader::open(fasta, gzi)?)
            }
            Compression::Gzip => unreachable!(),
        };
        Ok(Some(Indexed {
            fai,
            src,
            raw: Vec::new(),
        }))
    }

    /// Appends bases `[start, end)` (0-based) of entry `i` to `out`.
    pub fn fetch(&mut self, i: usize, start: u64, end: u64, out: &mut Vec<u8>) -> Result<()> {
        let e = &self.fai.entries[i];
        let end = end.min(e.len);
        if start >= end {
            return Ok(());
        }
        if e.line_bases == 0 {
            bail!("bad .fai entry for {}", String::from_utf8_lossy(&e.name));
        }
        let at = |p: u64| e.offset + (p / e.line_bases) * e.line_width + p % e.line_bases;
        let (from, to) = (at(start), at(end - 1) + 1);
        let n = (to - from) as usize;
        self.raw.clear();
        match &mut self.src {
            Src::Plain(f) => {
                f.seek(SeekFrom::Start(from))?;
                self.raw.resize(n, 0);
                f.read_exact(&mut self.raw)
                    .context("FASTA shorter than its .fai says (stale index?)")?;
            }
            Src::Bgzf(r) => r.read_at(from, n, &mut self.raw)?,
        }
        if memchr::memmem::find(&self.raw, b"\n>").is_some() {
            bail!(
                "index points outside sequence {} (stale .fai?)",
                String::from_utf8_lossy(&e.name)
            );
        }
        seq::strip_newlines(&self.raw, out);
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

    fn feed(&mut self, chunk: &[u8]) {
        let mut s = chunk;
        while let Some(i) = memchr(b'\n', s) {
            self.cur_bytes += i as u64 + 1;
            self.cur_bases += (i - seq::count_byte(&s[..i], b'\r')) as u64;
            self.end_line(true);
            s = &s[i + 1..];
        }
        self.cur_bytes += s.len() as u64;
        self.cur_bases += (s.len() - seq::count_byte(s, b'\r')) as u64;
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
    let mut head = Vec::new();
    let mut entries = Vec::new();
    let mut names = std::collections::HashSet::new();
    loop {
        let mut lines = Lines::default();
        if !r.next_streaming(&mut head, |c| {
            lines.feed(c);
            Ok(())
        })? {
            break;
        }
        if r.format() == Some(Format::Fastq) {
            bail!("faidx: FASTQ indexes are not supported");
        }
        lines.finish();
        let name = id_of(&head).to_vec();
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
            continue;
        }
        entries.push(Entry {
            name,
            len: lines.bases,
            offset: r.seq_offset(),
            line_bases: lines.lb,
            line_width: lines.lw,
        });
    }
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
