//! Reads: trim, interleave, deinterleave, and the drivers behind them and
//! `--pairs` (records two at a time, as interleaved mates).

use super::pieces;
use super::{write_record, Ctx, Files, Width, Wrap};
use crate::io::fasta::{id_of, Format, Reader};
use crate::io::output::Out;
use crate::io::scan::{self, FqRec};
use crate::qual;
use anyhow::{bail, Context, Result};
use clap::Args;
use std::path::PathBuf;

/// A record for per-read work: its sequence on one line.
pub struct Mate<'a> {
    pub head: &'a [u8],
    pub seq: &'a [u8],
    /// FASTQ qualities
    pub qual: Option<&'a [u8]>,
    /// FASTA line width to write it at (0: one line)
    pub width: usize,
}

impl Mate<'_> {
    /// Writes the record as it is.
    pub fn write_into(&self, t: &mut Vec<u8>) {
        self.write_part(t, self.head, 0..self.seq.len());
    }

    /// Writes bases `r` of the record, under header `head`.
    pub fn write_part(&self, t: &mut Vec<u8>, head: &[u8], r: std::ops::Range<usize>) {
        match self.qual {
            Some(q) => pieces::fastq_into(t, head, &self.seq[r.clone()], &q[r]),
            None => pieces::fasta_into(t, head, &self.seq[r], self.width),
        }
    }
}

/// Two mates as the per-read work left them: each one's text, whether it
/// passed, and its length as read.
pub struct Pair<'a> {
    pub text: [&'a [u8]; 2],
    pub keep: [bool; 2],
    pub len: [u64; 2],
}

impl Pair<'_> {
    /// Both mates passed.
    pub fn both(&self) -> bool {
        self.keep[0] && self.keep[1]
    }
}

/// The key two mates share: the ID without a `/1` or `/2` ending (the
/// description, where Illumina puts `1:N:0` and `2:N:0`, isn't part of it).
pub fn mate_key(head: &[u8]) -> &[u8] {
    let id = id_of(head);
    match id {
        [.., b'/', b'1' | b'2'] => &id[..id.len() - 2],
        _ => id,
    }
}

fn show(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

/// A first mate, held until its second arrives.
#[derive(Default)]
struct Held {
    text: Vec<u8>,
    key: Vec<u8>,
    keep: bool,
    len: u64,
}

/// Pairs records up in order, checking that they are mates.
#[derive(Default)]
struct Pairer {
    held: Option<Held>,
    spare: Held,
    n: u64,
}

impl Pairer {
    /// Takes the next record; with it a pair is complete and goes to
    /// `pair`, whose answer (false: stop) this returns.
    fn feed<P>(
        &mut self,
        text: &[u8],
        key: &[u8],
        keep: bool,
        len: u64,
        pair: &mut P,
    ) -> Result<bool>
    where
        P: FnMut(&Pair) -> Result<bool>,
    {
        self.n += 1;
        let Some(h) = self.held.take() else {
            let mut h = std::mem::take(&mut self.spare);
            h.text.clear();
            h.text.extend_from_slice(text);
            h.key.clear();
            h.key.extend_from_slice(key);
            (h.keep, h.len) = (keep, len);
            self.held = Some(h);
            return Ok(true);
        };
        if h.key != key {
            bail!(
                "records {} and {} are not mates ({} and {}): --pairs needs \
                 interleaved pairs (mate IDs equal, but for /1 and /2), as \
                 `mmft interleave` writes",
                self.n - 1,
                self.n,
                show(&h.key),
                show(key)
            );
        }
        let go = pair(&Pair {
            text: [&h.text, text],
            keep: [h.keep, keep],
            len: [h.len, len],
        })?;
        self.spare = h;
        Ok(go)
    }

    fn finish(&self) -> Result<()> {
        match &self.held {
            Some(h) => bail!(
                "{} records, an odd number: the last ({}) has no mate",
                self.n,
                show(&h.key)
            ),
            None => Ok(()),
        }
    }
}

/// A chunk of reads after per-read work: their texts and mate keys, and
/// for each its ends in those, whether it passed and its length.
#[derive(Default)]
struct Mates {
    text: Vec<u8>,
    keys: Vec<u8>,
    recs: Vec<(usize, usize, bool, u64)>,
}

/// Runs `work` on every record of `r` (adding its output to the text it
/// is given, and saying whether it passes), then hands the records two at
/// a time, as mates, to `pair` in input order; `pair` returning false
/// stops. Reads run in parallel chunks (FASTQ), other records in order.
/// Mates must share a [`mate_key`], and their number must be even.
pub fn pairs<S, N, W, P>(
    ctx: &Ctx,
    r: &mut Reader,
    w: &mut Width,
    init: N,
    work: W,
    mut pair: P,
) -> Result<()>
where
    N: Fn() -> S + Sync,
    W: Fn(&mut S, &mut Vec<u8>, &Mate) -> bool + Sync,
    P: FnMut(&Pair) -> Result<bool>,
{
    let mut pr = Pairer::default();
    r.skip_counts();
    if r.peek_format()? == Some(Format::Fastq) {
        let mut stopped = false;
        scan::fastq_records(
            r,
            ctx.threads,
            init,
            Mates::default,
            |s, o: &mut Mates, rec: &FqRec| {
                let m = Mate {
                    head: rec.head,
                    seq: rec.seq,
                    qual: Some(rec.qual),
                    width: 0,
                };
                let keep = work(s, &mut o.text, &m);
                o.keys.extend_from_slice(mate_key(rec.head));
                o.recs
                    .push((o.text.len(), o.keys.len(), keep, rec.seq.len() as u64));
            },
            |o| {
                let (mut t0, mut k0) = (0, 0);
                for &(t, k, keep, len) in &o.recs {
                    if !pr.feed(&o.text[t0..t], &o.keys[k0..k], keep, len, &mut pair)? {
                        stopped = true;
                        return Ok(false);
                    }
                    (t0, k0) = (t, k);
                }
                Ok(true)
            },
        )?;
        if stopped {
            return Ok(());
        }
        return pr.finish();
    }
    let mut s = init();
    let mut t = Vec::new();
    while let Some(rec) = r.next()? {
        let width = w.for_raw(rec.seq);
        let bases = rec.bases();
        let m = Mate {
            head: rec.head,
            seq: &bases,
            qual: rec.qual,
            width,
        };
        t.clear();
        let keep = work(&mut s, &mut t, &m);
        let len = bases.len() as u64;
        if !pr.feed(&t, mate_key(rec.head), keep, len, &mut pair)? {
            return Ok(());
        }
    }
    pr.finish()
}

/// Runs `work` on every record of `r` as [`pairs`] does, and hands the
/// text of each that passes to `emit`, in input order.
fn singles<S, N, W, E>(
    ctx: &Ctx,
    r: &mut Reader,
    w: &mut Width,
    init: N,
    work: W,
    mut emit: E,
) -> Result<()>
where
    N: Fn() -> S + Sync,
    W: Fn(&mut S, &mut Vec<u8>, &Mate) -> bool + Sync,
    E: FnMut(&[u8]) -> Result<()>,
{
    let keep = |s: &mut S, t: &mut Vec<u8>, m: &Mate| {
        let at = t.len();
        if !work(s, t, m) {
            t.truncate(at);
        }
    };
    r.skip_counts();
    if r.peek_format()? == Some(Format::Fastq) {
        return scan::fastq_records(
            r,
            ctx.threads,
            init,
            Vec::new,
            |s, t: &mut Vec<u8>, rec: &FqRec| {
                let m = Mate {
                    head: rec.head,
                    seq: rec.seq,
                    qual: Some(rec.qual),
                    width: 0,
                };
                keep(s, t, &m);
            },
            |t| {
                emit(&t)?;
                Ok(true)
            },
        );
    }
    let mut s = init();
    let mut t = Vec::new();
    while let Some(rec) = r.next()? {
        let width = w.for_raw(rec.seq);
        let bases = rec.bases();
        let m = Mate {
            head: rec.head,
            seq: &bases,
            qual: rec.qual,
            width,
        };
        t.clear();
        keep(&mut s, &mut t, &m);
        emit(&t)?;
    }
    Ok(())
}

#[derive(Args, Debug)]
#[command(
    after_help = "Reads are trimmed in cutadapt's order: first -b and -e (cutadapt -u N \
-u -N), then low-quality ends (-q, cutadapt -q, BWA's algorithm: from an end inwards, \
the bases are cut where the sum of cutoff minus quality is largest), then reads shorter \
than -m are dropped. Qualities are Phred+33. FASTA takes -b, -e and -m. With --pairs \
(interleaved input) a pair is kept only if both mates are long enough, as cutadapt and \
fastp do.

Examples:
  mmft trim -q 20 -m 50 reads.fq.gz > trimmed.fq      3' ends below Q20, then >= 50 bases
  mmft trim -q 10,20 reads.fq                         5' ends below Q10, 3' ends below Q20
  mmft trim -b 10 -e 5 reads.fq                       the first 10 and last 5 bases off
  mmft interleave r1.fq.gz r2.fq.gz | mmft trim --pairs -q 20 -m 50 | \\
      mmft deinterleave -1 t1.fq.gz -2 t2.fq.gz       pairs, both mates kept or neither"
)]
pub struct TrimArgs {
    #[command(flatten)]
    pub input: Files,
    /// Trim low-quality ends: CUTOFF for the 3' end, or FRONT,BACK for both
    /// (as cutadapt -q)
    #[arg(short = 'q', long, value_name = "[5',]3'")]
    pub quality: Option<String>,
    /// Remove N bases from the start of every read first
    #[arg(short = 'b', long, value_name = "N", default_value_t = 0)]
    pub begin: usize,
    /// Remove N bases from the end of every read first
    #[arg(short = 'e', long, value_name = "N", default_value_t = 0)]
    pub end: usize,
    /// Drop reads shorter than N after trimming
    #[arg(short = 'm', long, value_name = "N", default_value_t = 0)]
    pub min_len: usize,
    /// Interleaved pairs: keep a pair only if both mates pass -m
    #[arg(long)]
    pub pairs: bool,
    #[command(flatten)]
    pub wrap: Wrap,
}

/// The cutoffs of `-q`: `B` (3' only) or `F,B`.
fn cutoffs(s: &str) -> Result<(u8, u8)> {
    let bad = || format!("bad -q '{s}': give a cutoff (20) or a 5' and a 3' one (10,20)");
    let v: Vec<u8> = s
        .split(',')
        .map(|t| t.trim().parse::<u8>())
        .collect::<std::result::Result<_, _>>()
        .with_context(bad)?;
    match v[..] {
        [b] => Ok((0, b)),
        [f, b] => Ok((f, b)),
        _ => bail!(bad()),
    }
}

pub fn trim(ctx: &Ctx, a: &TrimArgs) -> Result<()> {
    let cut = a.quality.as_deref().map(cutoffs).transpose()?;
    if cut.is_none() && a.begin == 0 && a.end == 0 && a.min_len == 0 {
        bail!("nothing to do: give -q CUTOFF, -b N, -e N and/or -m N");
    }
    let mut out = ctx.out()?;
    let mut w = Width::new(&a.wrap, 80);
    let work = |_: &mut (), t: &mut Vec<u8>, m: &Mate| {
        let n = m.seq.len();
        let s = a.begin.min(n);
        let mut r = s..n.saturating_sub(a.end).max(s);
        if let (Some((f, b)), Some(q)) = (cut, m.qual) {
            let k = qual::trim(&q[r.clone()], f, b);
            r = r.start + k.start..r.start + k.end;
        }
        if r.len() < a.min_len {
            return false;
        }
        m.write_part(t, m.head, r);
        true
    };
    ctx.each_input(&a.input.files, |_, _, r| {
        if cut.is_some() && r.peek_format()? != Some(Format::Fastq) && r.peek_format()?.is_some() {
            bail!("-q trims by base quality, so it needs FASTQ");
        }
        if a.pairs {
            pairs(
                ctx,
                r,
                &mut w,
                || (),
                work,
                |p| {
                    if p.both() {
                        out.put(p.text[0])?;
                        out.put(p.text[1])?;
                    }
                    Ok(true)
                },
            )
        } else {
            singles(ctx, r, &mut w, || (), work, |t| Ok(out.put(t)?))
        }
    })?;
    Ok(out.finish()?)
}

#[derive(Args, Debug)]
#[command(
    after_help = "Writes R1's first record, R2's first, R1's second, and so on: the \
interleaved input that --pairs reads. Mates must have the same ID, but for a /1 or /2 at \
its end (descriptions may differ, as Illumina's 1:N:0 and 2:N:0 do), and the files the same \
number of records; anything else is an error.

Examples:
  mmft interleave r1.fq.gz r2.fq.gz > pairs.fq
  mmft interleave -o pairs.fq.gz r1.fq.gz r2.fq.gz      written as BGZF"
)]
pub struct InterleaveArgs {
    /// First mates (R1): FASTQ or FASTA, plain, gzip or BGZF
    #[arg(value_name = "R1")]
    pub r1: PathBuf,
    /// Second mates (R2)
    #[arg(value_name = "R2")]
    pub r2: PathBuf,
    #[command(flatten)]
    pub wrap: Wrap,
}

pub fn interleave(ctx: &Ctx, a: &InterleaveArgs) -> Result<()> {
    let mut out = ctx.out()?;
    // records are copied as they are, unless -w gives a width
    let w = Width::new(&a.wrap, 80);
    let mut buf = Vec::new();
    let (n1, n2) = (a.r1.display().to_string(), a.r2.display().to_string());
    let mut r1 = ctx.reader(Some(&a.r1))?;
    let mut r2 = ctx.reader(Some(&a.r2))?;
    r1.skip_counts();
    r2.skip_counts();
    let mut n = 0u64;
    loop {
        let (x, y) = (
            r1.next().with_context(|| format!("reading {n1}"))?,
            r2.next().with_context(|| format!("reading {n2}"))?,
        );
        let (x, y) = match (x, y) {
            (Some(x), Some(y)) => (x, y),
            (None, None) => break,
            (Some(_), None) => bail!("{n2} ended after {n} records, but {n1} has more"),
            (None, Some(_)) => bail!("{n1} ended after {n} records, but {n2} has more"),
        };
        n += 1;
        if mate_key(x.head) != mate_key(y.head) {
            bail!(
                "record {n}: {} in {n1} and {} in {n2} are not mates (IDs must be \
                 equal, but for /1 and /2)",
                show(x.id()),
                show(y.id())
            );
        }
        if x.qual.is_some() != y.qual.is_some() {
            bail!("{n1} and {n2} are not both FASTQ (or both FASTA)");
        }
        write_record(&mut out, x.head, x.seq, x.qual, &w, &mut buf)?;
        write_record(&mut out, y.head, y.seq, y.qual, &w, &mut buf)?;
    }
    Ok(out.finish()?)
}

#[derive(Args, Debug)]
#[command(
    after_help = "Splits interleaved pairs (R1, R2, R1, R2, ...) into two files, checking \
that each pair are mates (the same ID, but for /1 and /2) and that the number of records is \
even. Names ending .gz or .bgz are written as BGZF.

Examples:
  mmft deinterleave -1 r1.fq.gz -2 r2.fq.gz pairs.fq
  mmft trim --pairs -q 20 -m 50 pairs.fq | mmft deinterleave -1 t1.fq -2 t2.fq"
)]
pub struct DeinterleaveArgs {
    #[command(flatten)]
    pub input: Files,
    /// Where the first mates go
    #[arg(short = '1', long = "out1", value_name = "FILE", required = true)]
    pub out1: PathBuf,
    /// Where the second mates go
    #[arg(short = '2', long = "out2", value_name = "FILE", required = true)]
    pub out2: PathBuf,
    #[command(flatten)]
    pub wrap: Wrap,
}

pub fn deinterleave(ctx: &Ctx, a: &DeinterleaveArgs) -> Result<()> {
    if ctx.output.is_some() {
        bail!("deinterleave writes to -1 and -2, not -o");
    }
    let mut o1 = Out::open(Some(&a.out1), ctx.threads)?;
    let mut o2 = Out::open(Some(&a.out2), ctx.threads)?;
    let mut w = Width::new(&a.wrap, 80);
    ctx.each_input(&a.input.files, |_, _, r| {
        pairs(
            ctx,
            r,
            &mut w,
            || (),
            |_, t, m| {
                m.write_into(t);
                true
            },
            |p| {
                o1.put(p.text[0])?;
                o2.put(p.text[1])?;
                Ok(true)
            },
        )
    })?;
    o1.finish()?;
    Ok(o2.finish()?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mate_keys() {
        assert_eq!(mate_key(b"r1/1 x"), b"r1");
        assert_eq!(mate_key(b"r1/2"), b"r1");
        assert_eq!(mate_key(b"M0:1:2 1:N:0:1"), b"M0:1:2");
        assert_eq!(mate_key(b"r1/3"), b"r1/3");
        assert_eq!(mate_key(b"SRR1.1"), b"SRR1.1");
    }

    #[test]
    fn cutoff_forms() {
        assert_eq!(cutoffs("20").unwrap(), (0, 20));
        assert_eq!(cutoffs("10,20").unwrap(), (10, 20));
        assert!(cutoffs("x").is_err() && cutoffs("1,2,3").is_err());
    }

    #[test]
    fn pairer_pairs_and_checks() {
        let mut got = Vec::new();
        let mut p = Pairer::default();
        let mut each = |x: &Pair| {
            got.push((x.text[0].to_vec(), x.text[1].to_vec(), x.both()));
            Ok(true)
        };
        p.feed(b"a1", b"a", true, 2, &mut each).unwrap();
        p.feed(b"a2", b"a", false, 2, &mut each).unwrap();
        p.feed(b"b1", b"b", true, 2, &mut each).unwrap();
        assert!(p.finish().is_err());
        assert!(p.feed(b"c2", b"c", true, 2, &mut each).is_err());
        assert_eq!(got, [(b"a1".to_vec(), b"a2".to_vec(), false)]);
    }
}
