//! Commands that hold or regroup records: sample, sort, dedup, merge, split.

use super::pieces::{self, Pool};
use super::reads;
use super::{write_record, Ctx, Files, Width, Wrap};
use crate::io::fasta::{id_of, Format, Reader, Record};
use crate::io::input::Inputs;
use crate::io::output::Out;
use crate::io::progress::Counter;
use crate::io::scan::{self, FqRec};
use crate::seq;
use crate::util::{natural_cmp, parse_size, Rng};
use anyhow::{bail, Result};
use clap::{ArgGroup, Args};
use std::collections::HashSet;
use std::hash::{BuildHasherDefault, Hasher};
use std::ops::Range;
use std::path::{Path, PathBuf};

#[derive(Args, Debug)]
#[command(group(ArgGroup::new("how").required(true).args(["number", "proportion", "size"])))]
#[command(
    after_help = "Sampling is reproducible: the same --seed gives the same records. \
Records come out in input order. -n keeps N records in memory; -p streams; -s reads the \
file twice (so it needs a file, not stdin). With --pairs (interleaved mates), pairs are \
sampled: -n counts pairs, and -s counts both mates' bases.

Examples:
  mmft sample -n 1000 reads.fq.gz
  mmft sample -p 0.1 --seed 7 asm.fa
  mmft sample --pairs -s 50Mb pairs.fq.gz        pairs totalling 50 Mb"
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
    /// Interleaved pairs: sample pairs, both mates together
    #[arg(long)]
    pub pairs: bool,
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
    after_help = "Keeps the first copy. Sequences are compared ignoring case, and IDs \
exactly, by a 128-bit hash (16 bytes per distinct record; a false match is about 1 in \
10^20 even for a billion records). FASTQ is read in parallel chunks. The number of \
dropped records is printed to stderr."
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
    /// (with --quiet, without the start line and summary there)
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
        self.seq.extend_from_slice(r.raw);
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
    write_record(out, rec.head, rec.raw, rec.qual, w, &mut Vec::new())
}

/// The reads of a FASTQ chunk, written out, and where each ends in that
/// text, with its key.
type Reads<K> = (Vec<u8>, Vec<(usize, K)>);

/// Hands every read of FASTQ reader `r` to `each`, in input order, as the
/// text it is written as, with `key` (computed for each read on the worker
/// threads, given a scratch buffer). Reading, formatting and keys run in
/// parallel chunks; only `each` (keeping or dropping reads, say) is serial.
fn fastq_reads<K, F, G>(ctx: &Ctx, r: &mut Reader, key: F, mut each: G) -> Result<()>
where
    K: Send,
    F: Fn(&mut Vec<u8>, &FqRec) -> K + Sync,
    G: FnMut(&[u8], K) -> Result<()>,
{
    let texts = Pool::default();
    scan::fastq_records(
        r,
        ctx.threads,
        Vec::new,
        || (texts.get(), Vec::new()),
        |buf, (t, ends): &mut Reads<K>, rec| {
            let k = key(buf, rec);
            pieces::fastq_into(t, rec.head, rec.seq, rec.qual);
            ends.push((t.len(), k));
        },
        |(t, ends)| {
            let mut s = 0;
            for (e, k) in ends {
                each(&t[s..e], k)?;
                s = e;
            }
            texts.put(t);
            Ok(true)
        },
    )
}

/// Where the FASTA record after the one at `p` starts (a `>` at a line
/// start), or the end.
fn next_start(map: &[u8], p: usize) -> usize {
    memchr::memmem::find(&map[p..], b"\n>").map_or(map.len(), |k| p + k + 1)
}

/// A FASTA record's header (without `>` and line ending) and raw sequence,
/// as the reader gives them.
fn split_record(rec: &[u8]) -> (&[u8], &[u8]) {
    let h = memchr::memchr(b'\n', rec).unwrap_or(rec.len());
    let head = &rec[1..h];
    let head = head.strip_suffix(b"\r").unwrap_or(head);
    (head, &rec[(h + 1).min(rec.len())..])
}

/// Hands every record of the memory-mapped FASTA `map`, from the record at
/// `from`, to `each` in input order, as its bytes (header line to the next
/// record), with `key` computed for it on the worker threads. Each worker
/// takes the records starting in its 4 MiB of the file, reading on past
/// its end for the last one; nothing is copied. The bytes done are counted
/// into `progress`.
fn mapped_records<'m, K, F, G>(
    map: &'m memmap2::Mmap,
    from: usize,
    threads: usize,
    progress: Option<Counter>,
    key: F,
    mut each: G,
) -> Result<()>
where
    K: Send,
    F: Fn(&mut Vec<u8>, &[u8]) -> K + Sync,
    G: FnMut(&'m [u8], K) -> Result<()>,
{
    const CHUNK: usize = 4 << 20;
    let d: &'m [u8] = map;
    let mut s = from;
    let mut released = from;
    crate::par::ordered(
        threads,
        move || -> Result<Option<(usize, usize)>> {
            let r = (s < d.len()).then(|| (s, (s + CHUNK).min(d.len())));
            s += CHUNK;
            Ok(r)
        },
        Vec::new,
        |buf, (s, e)| {
            let mut recs = Vec::new();
            // the first record starting here
            let mut p = if s == from {
                from
            } else {
                next_start(d, s - 1)
            };
            while p < e {
                let q = next_start(d, p);
                recs.push((p, q, key(buf, &d[p..q])));
                p = q;
            }
            recs
        },
        |recs| {
            let upto = recs.last().map_or(released, |r| r.0);
            let end = recs.last().map(|r| r.1);
            for (p, q, k) in recs {
                each(&d[p..q], k)?;
            }
            if let (Some(c), Some(e)) = (&progress, end) {
                c.reach(e as u64);
            }
            // pages behind the records done leave this process (they stay
            // in the page cache), as when the reader reads a mapped file
            #[cfg(unix)]
            // Safety: a read-only file-backed map: dropped pages are read
            // again from the page cache if touched.
            unsafe {
                let _ = map.unchecked_advise_range(
                    memmap2::UncheckedAdvice::DontNeed,
                    released,
                    upto - released,
                );
            }
            released = upto;
            Ok(())
        },
    )
}

/// Writes record `rec` (bytes as `mapped_records` gives them) as the
/// reader's record would be written.
fn write_mapped(out: &mut Out, rec: &[u8], w: &Width, buf: &mut Vec<u8>) -> std::io::Result<()> {
    let (head, raw) = split_record(rec);
    write_record(out, head, raw, None, w, buf)
}

/// A hasher for keys that are already uniform 128-bit digests: it folds
/// them rather than hashing again.
#[derive(Default)]
struct Fold(u64);

impl Hasher for Fold {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, b: &[u8]) {
        for c in b.chunks(8) {
            let mut x = [0u8; 8];
            x[..c.len()].copy_from_slice(c);
            self.0 = (self.0 ^ u64::from_le_bytes(x)).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        }
    }
    fn write_u128(&mut self, x: u128) {
        self.0 = x as u64 ^ (x >> 64) as u64;
    }
}

/// A set of 128-bit digests.
type Digests = HashSet<u128, BuildHasherDefault<Fold>>;

/// `sample --pairs`: as `sample`, a pair at a time.
fn sample_pairs(ctx: &Ctx, a: &SampleArgs) -> Result<()> {
    let mut out = ctx.out()?;
    let mut w = Width::new(&a.wrap, 80);
    let mut rng = Rng::new(a.seed);
    // every mate as it is written
    let text = |_: &mut (), t: &mut Vec<u8>, m: &reads::Mate| {
        m.write_into(t);
        true
    };
    if let Some(p) = a.proportion {
        if !(0.0..=1.0).contains(&p) {
            bail!("--proportion must be between 0 and 1");
        }
        ctx.each_input(&a.input.files, |_, _, r| {
            reads::pairs(
                ctx,
                r,
                &mut w,
                || (),
                text,
                |x| {
                    if rng.unit() < p {
                        out.put(x.text[0])?;
                        out.put(x.text[1])?;
                    }
                    Ok(true)
                },
            )
        })?;
        return Ok(out.finish()?);
    }
    if let Some(n) = a.number {
        if n == 0 {
            bail!("sample number must be greater than zero");
        }
        ctx.each_input(&a.input.files, |lab, _, r| {
            // reservoir sampling of pairs, as for records
            let mut kept: Vec<(u64, Vec<u8>)> = Vec::new();
            let mut i = 0u64;
            reads::pairs(
                ctx,
                r,
                &mut w,
                || (),
                text,
                |x| {
                    let slot = if i < n {
                        kept.push((i, Vec::new()));
                        kept.last_mut()
                    } else {
                        let j = rng.below(i + 1);
                        (j < n).then(|| &mut kept[j as usize])
                    };
                    if let Some(s) = slot {
                        s.0 = i;
                        s.1.clear();
                        s.1.extend_from_slice(x.text[0]);
                        s.1.extend_from_slice(x.text[1]);
                    }
                    i += 1;
                    Ok(true)
                },
            )?;
            if i < n {
                mmio::log::warn!("{lab} has only {i} pairs; all kept");
            }
            kept.sort_unstable_by_key(|x| x.0);
            for (_, t) in &kept {
                out.put(t)?;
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
        // the pairs' sizes, then the same draws as for records
        let mut lens = Vec::new();
        let mut r = ctx.reader(Some(&path))?;
        reads::pairs(
            ctx,
            &mut r,
            &mut w,
            || (),
            |_, _, _| true,
            |x| {
                lens.push(x.len[0] + x.len[1]);
                Ok(true)
            },
        )?;
        let keep = pick_size(&lens, target, &mut rng, &lab);
        let mut r = ctx.reader(Some(&path))?;
        let mut i = 0;
        reads::pairs(
            ctx,
            &mut r,
            &mut w,
            || (),
            text,
            |x| {
                if keep[i] {
                    out.put(x.text[0])?;
                    out.put(x.text[1])?;
                }
                i += 1;
                Ok(true)
            },
        )?;
    }
    Ok(out.finish()?)
}

/// Which of the records (or pairs) of sizes `lens` `sample -s` keeps: random
/// ones until they total at least `target`, or all.
fn pick_size(lens: &[u64], target: u64, rng: &mut Rng, lab: &str) -> Vec<bool> {
    let total: u64 = lens.iter().sum();
    let mut keep = vec![false; lens.len()];
    if total <= target {
        mmio::log::warn!("{lab} has only {total} bases; all kept");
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
    keep
}

pub fn sample(ctx: &Ctx, a: &SampleArgs) -> Result<()> {
    if a.pairs {
        return sample_pairs(ctx, a);
    }
    let mut out = ctx.out()?;
    let w = Width::new(&a.wrap, 80);
    let mut rng = Rng::new(a.seed);
    if let Some(p) = a.proportion {
        if !(0.0..=1.0).contains(&p) {
            bail!("--proportion must be between 0 and 1");
        }
        ctx.each_input(&a.input.files, |_, _, r| {
            r.skip_counts();
            if ctx.threads > 1 && r.peek_format()? == Some(Format::Fastq) {
                // the same draws in the same order, so the same reads
                fastq_reads(
                    ctx,
                    r,
                    |_, _| (),
                    |t, ()| {
                        if rng.unit() < p {
                            out.put(t)?;
                        }
                        Ok(())
                    },
                )?;
            } else if let Some((map, from)) = (ctx.threads > 1).then(|| r.take_map()).flatten() {
                let progress = r.progress();
                let mut buf = Vec::new();
                mapped_records(
                    &map,
                    from,
                    ctx.threads,
                    progress,
                    |_, _| (),
                    |rec, ()| {
                        if rng.unit() < p {
                            write_mapped(&mut out, rec, &w, &mut buf)?;
                        }
                        Ok(())
                    },
                )?;
            }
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
            r.skip_counts();
            if ctx.threads > 1 && r.peek_format()? == Some(Format::Fastq) {
                // the same draws in the same order; reads kept as their text
                let mut kept: Vec<(u64, Vec<u8>)> = Vec::new();
                fastq_reads(
                    ctx,
                    r,
                    |_, _| (),
                    |t, ()| {
                        if i < n {
                            kept.push((i, t.to_vec()));
                        } else {
                            let j = rng.below(i + 1);
                            if j < n {
                                let slot = &mut kept[j as usize];
                                slot.0 = i;
                                slot.1.clear();
                                slot.1.extend_from_slice(t);
                            }
                        }
                        i += 1;
                        Ok(())
                    },
                )?;
                if i < n {
                    mmio::log::warn!("{lab} has only {i} records; all kept");
                }
                kept.sort_unstable_by_key(|x| x.0);
                for (_, t) in &kept {
                    out.put(t)?;
                }
                return Ok(());
            }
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
                mmio::log::warn!("{lab} has only {i} records; all kept");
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
        let keep = pick_size(&lens, target, &mut rng, &lab);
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
                        seq: put(&mut data, rec.raw),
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
    // records are told apart by a 128-bit digest of the ID or sequence
    let mut seen = Digests::default();
    let mut buf = Vec::new();
    let mut dropped = 0u64;
    let key = |buf: &mut Vec<u8>, head: &[u8], raw: &[u8]| {
        if a.name {
            return xxhash_rust::xxh3::xxh3_128(id_of(head));
        }
        let h = seq_hash(raw, false, buf);
        match a.both_strands {
            true => h.min(seq_hash(raw, true, buf)),
            false => h,
        }
    };
    ctx.each_input(&a.input.files, |_, _, r| {
        r.skip_counts();
        if ctx.threads > 1 && r.peek_format()? == Some(Format::Fastq) {
            fastq_reads(
                ctx,
                r,
                |buf, rec| key(buf, rec.head, rec.seq),
                |t, k| {
                    if seen.insert(k) {
                        out.put(t)?;
                    } else {
                        dropped += 1;
                    }
                    Ok(())
                },
            )?;
        } else if let Some((map, from)) = (ctx.threads > 1).then(|| r.take_map()).flatten() {
            let progress = r.progress();
            mapped_records(
                &map,
                from,
                ctx.threads,
                progress,
                |buf, rec| {
                    let (head, raw) = split_record(rec);
                    key(buf, head, raw)
                },
                |rec, k| {
                    if seen.insert(k) {
                        write_mapped(&mut out, rec, &w, &mut buf)?;
                    } else {
                        dropped += 1;
                    }
                    Ok(())
                },
            )?;
        }
        while let Some(rec) = r.next()? {
            if seen.insert(key(&mut buf, rec.head, rec.raw)) {
                write_owned(&mut out, &rec, &w)?;
            } else {
                dropped += 1;
            }
        }
        Ok(())
    })?;
    out.finish()?;
    mmio::log::step!("dropped {dropped} duplicate record(s)");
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
            seq::for_each_piece(rec.raw, |p| {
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
                cur = Some(Out::open(a.dir.join(name), ctx.threads)?);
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
    mmio::log::step!("wrote {files} file(s) to {}", a.dir.display());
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
