//! Commands that hold or regroup records: sample, sort, dedup, merge, split.

use super::{write_record, Ctx, Files, Width, Wrap};
use crate::io::fasta::{id_of, Record};
use crate::io::input::Inputs;
use crate::io::output::Out;
use crate::seq;
use crate::util::{natural_cmp, parse_size, Rng};
use anyhow::{bail, Result};
use clap::{ArgGroup, Args};
use std::collections::HashSet;
use std::ops::Range;
use std::path::{Path, PathBuf};

#[derive(Args, Debug)]
#[command(group(ArgGroup::new("how").required(true).args(["number", "proportion", "size"])))]
#[command(
    after_help = "Sampling is reproducible: the same --seed gives the same records. \
Records come out in input order. -n keeps N records in memory; -p streams; -s reads the \
file twice (so it needs a file, not stdin)."
)]
pub struct SampleArgs {
    #[command(flatten)]
    pub input: Files,
    /// Number of records to keep (per input file)
    #[arg(short = 'n', long = "sample-number", value_name = "N")]
    pub number: Option<u64>,
    /// Keep each record with this probability (0-1)
    #[arg(short = 'p', long, value_name = "FRAC")]
    pub proportion: Option<f64>,
    /// Keep random records until they total at least this many bases (e.g. 10Mb, 3kb, 5Gb)
    #[arg(short = 's', long = "sample-size", value_name = "SIZE")]
    pub size: Option<String>,
    /// Random seed
    #[arg(long, value_name = "N", default_value_t = 11)]
    pub seed: u64,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
#[command(
    after_help = "Default: longest first (ties keep input order). All records are held in memory."
)]
pub struct SortArgs {
    #[command(flatten)]
    pub input: Files,
    /// Sort by ID in natural order (chr2 before chr10) instead of by length
    #[arg(short = 'n', long)]
    pub name: bool,
    /// Reverse the order (shortest first, or names Z-A)
    #[arg(short = 'r', long)]
    pub reverse: bool,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
#[command(
    after_help = "Keeps the first copy. Sequences are compared ignoring case, by a \
128-bit hash. The number of dropped records is printed to stderr."
)]
pub struct DedupArgs {
    #[command(flatten)]
    pub input: Files,
    /// Duplicates are records with the same ID (default: same sequence)
    #[arg(short = 'n', long)]
    pub name: bool,
    /// A sequence and its reverse complement count as duplicates
    #[arg(short = 'b', long, conflicts_with = "name")]
    pub both_strands: bool,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
pub struct MergeArgs {
    #[command(flatten)]
    pub input: Files,
    /// Print each record's name and 1-based start in the merged sequence to stderr
    #[arg(short = 't', long)]
    pub track: bool,
    /// Number of Ns to insert between records
    #[arg(short = 'p', long, value_name = "N", default_value_t = 0)]
    pub pad: usize,
    /// Header of the merged record
    #[arg(long, value_name = "NAME", default_value = "merged")]
    pub header: String,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
#[command(group(ArgGroup::new("how").required(true).args(["number", "parts", "by_id"])))]
#[command(
    after_help = "Files are named STEM_chunk_K.fa (K from 0) or ID.fa (.fq for FASTQ), in --dir. \
Mind the team file-count quota when splitting into many files."
)]
pub struct SplitArgs {
    #[command(flatten)]
    pub input: Files,
    /// Records per output file
    #[arg(short = 'n', long, value_name = "N")]
    pub number: Option<u64>,
    /// Number of output files (records spread evenly; needs a file, not stdin)
    #[arg(short = 'p', long, value_name = "N")]
    pub parts: Option<u64>,
    /// One file per record, named by ID
    #[arg(short = 'i', long)]
    pub by_id: bool,
    /// Output directory (created if missing)
    #[arg(short = 'd', long, value_name = "DIR", default_value = ".")]
    pub dir: PathBuf,
    /// Write BGZF-compressed .fa.gz files
    #[arg(short = 'z', long)]
    pub gzip: bool,
    #[command(flatten)]
    pub wrap: Wrap,
}

/// An owned copy of a record.
#[derive(Clone, Default)]
struct Owned {
    head: Vec<u8>,
    seq: Vec<u8>,
    qual: Option<Vec<u8>>,
}

impl Owned {
    fn set(&mut self, r: &Record) {
        self.head.clear();
        self.head.extend_from_slice(r.head);
        self.seq.clear();
        self.seq.extend_from_slice(r.seq);
        match (r.qual, &mut self.qual) {
            (Some(q), Some(v)) => {
                v.clear();
                v.extend_from_slice(q);
            }
            (q, v) => *v = q.map(|q| q.to_vec()),
        }
    }
}

/// Writes a record as read (FASTQ stays FASTQ), rewrapped if `-w` was given.
fn write_owned(out: &mut Out, rec: &Record, w: &Width) -> std::io::Result<()> {
    write_record(out, rec.head, rec.seq, rec.qual, w, &mut Vec::new())
}

pub fn sample(ctx: &Ctx, a: &SampleArgs) -> Result<()> {
    let mut out = ctx.out()?;
    let w = Width::new(&a.wrap, 80);
    let mut rng = Rng::new(a.seed);
    if let Some(p) = a.proportion {
        if !(0.0..=1.0).contains(&p) {
            bail!("--proportion must be between 0 and 1");
        }
        ctx.each_input(&a.input.files, |_, _, r| {
            while let Some(rec) = r.next()? {
                if rng.unit() < p {
                    write_owned(&mut out, &rec, &w)?;
                }
            }
            Ok(())
        })?;
        return Ok(out.finish()?);
    }
    if let Some(n) = a.number {
        if n == 0 {
            bail!("sample number must be greater than zero");
        }
        ctx.each_input(&a.input.files, |lab, _, r| {
            // reservoir sampling (Algorithm R), remembering input order
            let mut res: Vec<(u64, Owned)> = Vec::new();
            let mut i = 0u64;
            while let Some(rec) = r.next()? {
                if i < n {
                    let mut o = Owned::default();
                    o.set(&rec);
                    res.push((i, o));
                } else {
                    let j = rng.below(i + 1);
                    if j < n {
                        let slot = &mut res[j as usize];
                        slot.0 = i;
                        slot.1.set(&rec);
                    }
                }
                i += 1;
            }
            if i < n {
                eprintln!("mmft sample: {lab} has only {i} records; all kept");
            }
            res.sort_unstable_by_key(|x| x.0);
            let mut buf = Vec::new();
            for (_, o) in &res {
                write_record(&mut out, &o.head, &o.seq, o.qual.as_deref(), &w, &mut buf)?;
            }
            Ok(())
        })?;
        return Ok(out.finish()?);
    }
    let target = parse_size(a.size.as_deref().unwrap())?;
    let inputs = Inputs::new(&a.input.files)?;
    for (lab, path) in inputs.list() {
        let Some(path) = path else {
            bail!("sample -s reads its input twice, so it needs a file, not stdin");
        };
        let mut lens = Vec::new();
        let mut r = ctx.reader(Some(&path))?;
        let mut head = Vec::new();
        while let Some(n) = r.next_len(&mut head)? {
            lens.push(n);
        }
        let total: u64 = lens.iter().sum();
        let mut keep = vec![false; lens.len()];
        if total <= target {
            eprintln!("mmft sample: {lab} has only {total} bases; all kept");
            keep.iter_mut().for_each(|k| *k = true);
        } else {
            let mut idx: Vec<u32> = (0..lens.len() as u32).collect();
            let mut got = 0u64;
            for k in 0..idx.len() {
                let j = k + rng.below((idx.len() - k) as u64) as usize;
                idx.swap(k, j);
                keep[idx[k] as usize] = true;
                got += lens[idx[k] as usize];
                if got >= target {
                    break;
                }
            }
        }
        let mut r = ctx.reader(Some(&path))?;
        let mut i = 0;
        while let Some(rec) = r.next()? {
            if keep[i] {
                write_owned(&mut out, &rec, &w)?;
            }
            i += 1;
        }
    }
    Ok(out.finish()?)
}

pub fn sort(ctx: &Ctx, a: &SortArgs) -> Result<()> {
    // records as positions: in the file's mapping when it is memory-mapped
    // (nothing copied), else in an arena
    let mut stores: Vec<Store> = Vec::new();
    let mut recs: Vec<Pos> = Vec::new();
    ctx.each_input(&a.input.files, |_, _, r| {
        let k = stores.len();
        match r.share_map() {
            Some(m) => {
                while let Some(sp) = r.next_span()? {
                    let n = r.record(&sp).seq_len() as u64;
                    recs.push(Pos {
                        store: k,
                        head: sp.head,
                        seq: sp.seq,
                        qual: sp.qual,
                        bases: n,
                    });
                }
                stores.push(Store::Map(m));
            }
            None => {
                let mut data = Vec::new();
                let put = |data: &mut Vec<u8>, b: &[u8]| {
                    data.extend_from_slice(b);
                    data.len() - b.len()..data.len()
                };
                while let Some(rec) = r.next()? {
                    recs.push(Pos {
                        store: k,
                        head: put(&mut data, rec.head),
                        seq: put(&mut data, rec.seq),
                        qual: rec.qual.map(|q| put(&mut data, q)),
                        bases: rec.seq_len() as u64,
                    });
                }
                stores.push(Store::Arena(data));
            }
        }
        Ok(())
    })?;
    let bytes = |k: usize| -> &[u8] {
        match &stores[k] {
            Store::Map(m) => m,
            Store::Arena(v) => v,
        }
    };
    if a.name {
        recs.sort_by(|x, y| {
            let o = natural_cmp(
                id_of(&bytes(x.store)[x.head.clone()]),
                id_of(&bytes(y.store)[y.head.clone()]),
            );
            if a.reverse {
                o.reverse()
            } else {
                o
            }
        });
    } else if a.reverse {
        recs.sort_by_key(|x| x.bases);
    } else {
        recs.sort_by_key(|x| std::cmp::Reverse(x.bases));
    }
    let mut out = ctx.out()?;
    let w = Width::new(&a.wrap, 80);
    let mut buf = Vec::new();
    for p in recs {
        let d = bytes(p.store);
        let q = p.qual.map(|q| &d[q]);
        write_record(&mut out, &d[p.head], &d[p.seq], q, &w, &mut buf)?;
    }
    Ok(out.finish()?)
}

/// Where a record is held (for `sort`).
struct Pos {
    store: usize,
    head: Range<usize>,
    seq: Range<usize>,
    qual: Option<Range<usize>>,
    bases: u64,
}

enum Store {
    Map(std::sync::Arc<memmap2::Mmap>),
    Arena(Vec<u8>),
}

/// 128-bit XXH3 of a sequence, case-insensitive and ignoring line breaks
/// (fed in cache-sized pieces), optionally of its reverse complement.
fn seq_hash(raw: &[u8], rc: bool, buf: &mut Vec<u8>) -> u128 {
    let mut h = xxhash_rust::xxh3::Xxh3::new();
    let f = |p: &mut Vec<u8>| -> Result<(), std::convert::Infallible> {
        p.make_ascii_uppercase();
        h.update(p);
        Ok(())
    };
    let _ = if rc {
        seq::revcomp_pieces(raw, buf, f)
    } else {
        seq::clean_pieces(raw, buf, f)
    };
    h.digest128()
}

pub fn dedup(ctx: &Ctx, a: &DedupArgs) -> Result<()> {
    let mut out = ctx.out()?;
    let w = Width::new(&a.wrap, 80);
    let mut names: HashSet<Vec<u8>> = HashSet::new();
    let mut hashes: HashSet<u128> = HashSet::new();
    let mut buf = Vec::new();
    let mut dropped = 0u64;
    ctx.each_input(&a.input.files, |_, _, r| {
        while let Some(rec) = r.next()? {
            let new = if a.name {
                names.insert(rec.id().to_vec())
            } else {
                let mut h = seq_hash(rec.seq, false, &mut buf);
                if a.both_strands {
                    h = h.min(seq_hash(rec.seq, true, &mut buf));
                }
                hashes.insert(h)
            };
            if new {
                write_owned(&mut out, &rec, &w)?;
            } else {
                dropped += 1;
            }
        }
        Ok(())
    })?;
    out.finish()?;
    eprintln!("mmft dedup: dropped {dropped} duplicate record(s)");
    Ok(())
}

/// Writes clean sequence pieces wrapped at a fixed width across calls.
struct LineWrap {
    width: usize,
    col: usize,
}

impl LineWrap {
    fn put(&mut self, out: &mut Out, mut s: &[u8]) -> std::io::Result<()> {
        if self.width == 0 {
            return out.put(s);
        }
        while !s.is_empty() {
            let take = (self.width - self.col).min(s.len());
            out.put(&s[..take])?;
            self.col += take;
            s = &s[take..];
            if self.col == self.width {
                out.byte(b'\n')?;
                self.col = 0;
            }
        }
        Ok(())
    }

    fn finish(&mut self, out: &mut Out) -> std::io::Result<()> {
        if self.col > 0 || self.width == 0 {
            out.byte(b'\n')?;
        }
        self.col = 0;
        Ok(())
    }
}

pub fn merge(ctx: &Ctx, a: &MergeArgs) -> Result<()> {
    let mut out = ctx.out()?;
    out.byte(b'>')?;
    out.put(a.header.as_bytes())?;
    out.byte(b'\n')?;
    let mut lw = LineWrap {
        width: a.wrap.width.unwrap_or(80),
        col: 0,
    };
    let pad = vec![b'N'; a.pad];
    let mut pos = 1u64;
    let mut first = true;
    let mut track: Vec<(Vec<u8>, u64)> = Vec::new();
    ctx.each_input(&a.input.files, |_, _, r| {
        while let Some(rec) = r.next()? {
            if !first && a.pad > 0 {
                lw.put(&mut out, &pad)?;
                pos += a.pad as u64;
            }
            first = false;
            if a.track {
                track.push((rec.id().to_vec(), pos));
            }
            let mut n = 0u64;
            let mut err = Ok(());
            seq::for_each_piece(rec.seq, |p| {
                n += p.len() as u64;
                if err.is_ok() {
                    err = lw.put(&mut out, p);
                }
            });
            err?;
            pos += n;
        }
        Ok(())
    })?;
    lw.finish(&mut out)?;
    out.finish()?;
    if a.track {
        let mut e = std::io::stderr().lock();
        for (name, start) in track {
            use std::io::Write;
            e.write_all(&name)?;
            writeln!(e, "\t{start}")?;
        }
    }
    Ok(())
}

fn stem(path: Option<&Path>) -> String {
    let Some(p) = path else {
        return "stdin".into();
    };
    let mut name = p
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| "out".into());
    for ext in [".gz", ".bgz"] {
        if let Some(s) = name.strip_suffix(ext) {
            name = s.to_string();
        }
    }
    for ext in [
        ".fasta", ".fa", ".fna", ".fas", ".faa", ".ffn", ".fastq", ".fq",
    ] {
        if let Some(s) = name.strip_suffix(ext) {
            name = s.to_string();
            break;
        }
    }
    name
}

fn safe_name(id: &[u8]) -> String {
    let s: String = id
        .iter()
        .map(|&b| {
            if b.is_ascii_alphanumeric() || matches!(b, b'.' | b'_' | b'-' | b'+' | b'=') {
                b as char
            } else {
                '_'
            }
        })
        .collect();
    if s.is_empty() || s.starts_with('.') {
        format!("_{s}")
    } else {
        s
    }
}

pub fn split(ctx: &Ctx, a: &SplitArgs) -> Result<()> {
    if ctx.output.is_some() {
        bail!("split writes files into --dir; -o is not used");
    }
    if a.number == Some(0) || a.parts == Some(0) {
        bail!("-n/-p must be greater than zero");
    }
    std::fs::create_dir_all(&a.dir)?;
    let gz = if a.gzip { ".gz" } else { "" };
    let w = Width::new(&a.wrap, 80);
    let inputs = Inputs::new(&a.input.files)?;
    let mut files = 0u64;
    let mut seen = HashSet::new();
    for (_, path) in inputs.list() {
        let st = stem(path.as_deref());
        let per = match (a.number, a.parts) {
            (Some(n), _) => n,
            (None, Some(p)) => {
                let Some(pp) = path.as_deref() else {
                    bail!("split -p needs a file, not stdin (it counts records first)");
                };
                let mut r = ctx.reader(Some(pp))?;
                let mut head = Vec::new();
                let mut n = 0u64;
                while r.next_streaming(&mut head, |_| Ok(()))? {
                    n += 1;
                }
                n.div_ceil(p).max(1)
            }
            _ => 1,
        };
        let mut r = ctx.reader(path.as_deref())?;
        let mut cur: Option<Out> = None;
        let mut in_chunk = 0u64;
        let mut chunk = 0u64;
        while let Some(rec) = r.next()? {
            if cur.is_none() {
                let ext = if rec.qual.is_some() { "fq" } else { "fa" };
                let ext = format!("{ext}{gz}");
                let name = if a.by_id {
                    // IDs that clash after sanitising get _1, _2, ... (never
                    // overwriting a file written earlier in this run)
                    let base = safe_name(rec.id());
                    let mut n = base.clone();
                    let mut k = 1;
                    while !seen.insert(n.clone()) {
                        n = format!("{base}_{k}");
                        k += 1;
                    }
                    format!("{n}.{ext}")
                } else {
                    format!("{st}_chunk_{chunk}.{ext}")
                };
                cur = Some(Out::open(Some(&a.dir.join(name)), ctx.threads)?);
                files += 1;
            }
            write_owned(cur.as_mut().unwrap(), &rec, &w)?;
            in_chunk += 1;
            if in_chunk == per {
                cur.take().unwrap().finish()?;
                in_chunk = 0;
                chunk += 1;
            }
        }
        if let Some(o) = cur {
            o.finish()?;
        }
    }
    eprintln!("mmft split: wrote {files} file(s) to {}", a.dir.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stems() {
        assert_eq!(stem(Some(Path::new("/a/b/x.fasta"))), "x");
        assert_eq!(stem(Some(Path::new("x.fa.gz"))), "x");
        assert_eq!(stem(Some(Path::new("x.y.fna"))), "x.y");
        assert_eq!(stem(None), "stdin");
        assert_eq!(safe_name(b"chr1/a|b"), "chr1_a_b");
    }
}
