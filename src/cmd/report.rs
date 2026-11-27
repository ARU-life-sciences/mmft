//! Reports: len, names, num, n50, stats, gc, comp, gaps.

use super::{Ctx, Files};
use crate::io::fai;
use crate::io::fasta::{id_of, Reader};
use crate::io::input::Inputs;
use crate::io::output::Out;
use crate::seq::{self, Comp};
use anyhow::Result;
use clap::Args;
use memchr::memchr2;
use std::io::Write;
use std::path::Path;

#[derive(Args, Debug)]
pub struct LenArgs {
    #[command(flatten)]
    pub input: Files,
    /// Prefix each line with the file name (automatic for several files)
    #[arg(short = 'H', long)]
    pub with_filename: bool,
}

#[derive(Args, Debug)]
pub struct NamesArgs {
    #[command(flatten)]
    pub input: Files,
    /// Print the full header line, not just the ID
    #[arg(short = 'f', long)]
    pub full: bool,
    /// Prefix each line with the file name (automatic for several files)
    #[arg(short = 'H', long)]
    pub with_filename: bool,
}

#[derive(Args, Debug)]
pub struct NumArgs {
    #[command(flatten)]
    pub input: Files,
}

#[derive(Args, Debug)]
pub struct PerRecordArgs {
    #[command(flatten)]
    pub input: Files,
    /// Prefix each line with the file name (automatic for several files)
    #[arg(short = 'H', long)]
    pub with_filename: bool,
}

#[derive(Args, Debug)]
pub struct StatsArgs {
    #[command(flatten)]
    pub input: Files,
    /// Shortest run of Ns that counts as a gap (splits contigs)
    #[arg(short = 'g', long, value_name = "N", default_value_t = 1)]
    pub gap: u64,
    /// One metric per line (metric, then a column per file)
    #[arg(short = 'T', long)]
    pub transpose: bool,
}

#[derive(Args, Debug)]
pub struct GapsArgs {
    #[command(flatten)]
    pub input: Files,
    /// Only report runs of at least N Ns
    #[arg(short = 'm', long, value_name = "N", default_value_t = 1)]
    pub min_len: u64,
}

/// Lengths per record: from a fresh .fai if there is one, else by reading.
fn lengths<F>(ctx: &Ctx, path: Option<&Path>, mut f: F) -> Result<()>
where
    F: FnMut(&[u8], &[u8], u64) -> Result<()>,
{
    if !ctx.no_index {
        if let Some(p) = path {
            if let Some(fai) = fai::load_if_fresh(p)? {
                for e in &fai.entries {
                    f(&e.name, &e.name, e.len)?;
                }
                return Ok(());
            }
        }
    }
    let mut r = ctx.reader(path)?;
    let mut head = Vec::new();
    while let Some(n) = r.next_len(&mut head)? {
        f(id_of(&head), &head, n)?;
    }
    Ok(())
}

fn label(out: &mut Out, show: bool, label: &str) -> std::io::Result<()> {
    if show {
        out.put(label.as_bytes())?;
        out.byte(b'\t')?;
    }
    Ok(())
}

pub fn len(ctx: &Ctx, a: &LenArgs) -> Result<()> {
    let inputs = Inputs::new(&a.input.files)?;
    let show = a.with_filename || inputs.len() > 1;
    let mut out = ctx.out()?;
    for (lab, path) in inputs.list() {
        lengths(ctx, path.as_deref(), |id, _, n| {
            label(&mut out, show, &lab)?;
            out.put(id)?;
            out.byte(b'\t')?;
            out.num(n)?;
            out.byte(b'\n')?;
            Ok(())
        })?;
    }
    Ok(out.finish()?)
}

pub fn names(ctx: &Ctx, a: &NamesArgs) -> Result<()> {
    let inputs = Inputs::new(&a.input.files)?;
    let show = a.with_filename || inputs.len() > 1;
    let mut out = ctx.out()?;
    for (lab, path) in inputs.list() {
        if !a.full {
            lengths(ctx, path.as_deref(), |id, _, _| {
                label(&mut out, show, &lab)?;
                out.put(id)?;
                out.byte(b'\n')?;
                Ok(())
            })?;
            continue;
        }
        let mut r = ctx.reader(path.as_deref())?;
        let mut head = Vec::new();
        while r.next_streaming(&mut head, |_| Ok(()))? {
            label(&mut out, show, &lab)?;
            out.put(&head)?;
            out.byte(b'\n')?;
        }
    }
    Ok(out.finish()?)
}

fn collect_lengths(ctx: &Ctx, path: Option<&Path>) -> Result<Vec<u64>> {
    let mut v = Vec::new();
    lengths(ctx, path, |_, _, n| {
        v.push(n);
        Ok(())
    })?;
    Ok(v)
}

pub fn num(ctx: &Ctx, a: &NumArgs) -> Result<()> {
    let inputs = Inputs::new(&a.input.files)?;
    let mut out = ctx.out()?;
    for (lab, path) in inputs.list() {
        let (mut n, mut bp) = (0u64, 0u64);
        lengths(ctx, path.as_deref(), |_, _, l| {
            n += 1;
            bp += l;
            Ok(())
        })?;
        out.put(lab.as_bytes())?;
        out.byte(b'\t')?;
        out.num(n)?;
        out.byte(b'\t')?;
        out.num(bp)?;
        out.byte(b'\n')?;
    }
    Ok(out.finish()?)
}

pub fn n50(ctx: &Ctx, a: &NumArgs) -> Result<()> {
    let inputs = Inputs::new(&a.input.files)?;
    let mut out = ctx.out()?;
    for (lab, path) in inputs.list() {
        let mut v = collect_lengths(ctx, path.as_deref())?;
        let total: u64 = v.iter().sum();
        v.sort_unstable_by(|a, b| b.cmp(a));
        out.put(lab.as_bytes())?;
        out.byte(b'\t')?;
        out.num(nx(&v, total, 50).0)?;
        out.byte(b'\n')?;
    }
    Ok(out.finish()?)
}

/// (Nx, Lx) for lengths sorted longest first.
pub fn nx(desc: &[u64], total: u64, x: u64) -> (u64, u64) {
    if total == 0 {
        return (0, 0);
    }
    let target = total as u128 * x as u128;
    let mut acc = 0u128;
    for (i, &l) in desc.iter().enumerate() {
        acc += l as u128;
        if acc * 100 >= target {
            return (l, i as u64 + 1);
        }
    }
    (0, 0)
}

/// Finds runs of N (gaps) in a streamed sequence; tracks contig lengths
/// (sequence between gaps of at least `min` Ns).
pub struct GapScan {
    min: u64,
    pos: u64,
    in_gap: bool,
    gap_start: u64,
    contig: u64,
    pub gaps: u64,
    pub list: Option<Vec<(u64, u64)>>,
}

impl GapScan {
    pub fn new(min: u64, keep_list: bool) -> Self {
        GapScan {
            min: min.max(1),
            pos: 0,
            in_gap: false,
            gap_start: 0,
            contig: 0,
            gaps: 0,
            list: keep_list.then(Vec::new),
        }
    }

    #[inline]
    pub fn feed(&mut self, s: &[u8], contigs: &mut Vec<u64>) {
        let mut i = 0;
        while i < s.len() {
            if !self.in_gap {
                match memchr2(b'N', b'n', &s[i..]) {
                    None => {
                        let b = (s.len() - i - seq::count_newlines(&s[i..])) as u64;
                        self.pos += b;
                        self.contig += b;
                        return;
                    }
                    Some(k) => {
                        let b = (k - seq::count_newlines(&s[i..i + k])) as u64;
                        self.pos += b;
                        self.contig += b;
                        i += k;
                        self.in_gap = true;
                        self.gap_start = self.pos;
                    }
                }
            } else {
                let mut nn = 0u64;
                while i < s.len() {
                    let x = s[i];
                    if x | 0x20 == b'n' {
                        nn += 1;
                    } else if x != b'\n' && x != b'\r' {
                        break;
                    }
                    i += 1;
                }
                self.pos += nn;
                if i < s.len() {
                    self.end_gap(contigs);
                }
            }
        }
    }

    /// Like `feed`, given the block's composition (lets N-free blocks skip
    /// the scan).
    #[inline]
    pub fn feed_counted(&mut self, s: &[u8], c: &Comp, contigs: &mut Vec<u64>) {
        if c.n == 0 && !self.in_gap {
            let b = s.len() as u64 - c.nl;
            self.pos += b;
            self.contig += b;
        } else {
            self.feed(s, contigs);
        }
    }

    fn end_gap(&mut self, contigs: &mut Vec<u64>) {
        self.in_gap = false;
        let glen = self.pos - self.gap_start;
        if glen >= self.min {
            if self.contig > 0 {
                contigs.push(self.contig);
            }
            self.contig = 0;
            self.gaps += 1;
            if let Some(l) = &mut self.list {
                l.push((self.gap_start, self.pos));
            }
        } else {
            self.contig += glen;
        }
    }

    /// Ends the current record; returns its length in bases.
    pub fn finish(&mut self, contigs: &mut Vec<u64>) -> u64 {
        if self.in_gap {
            self.end_gap(contigs);
        }
        if self.contig > 0 {
            contigs.push(self.contig);
        }
        let len = self.pos;
        self.pos = 0;
        self.contig = 0;
        len
    }
}

#[derive(Default)]
struct Stats {
    n_seqs: u64,
    total: u64,
    comp: Comp,
    min: u64,
    max: u64,
    n50: (u64, u64),
    n90: (u64, u64),
    aun: f64,
    contigs: u64,
    contig_n50: (u64, u64),
    gaps: u64,
}

fn pct(x: u64, of: u64) -> f64 {
    if of == 0 {
        0.0
    } else {
        x as f64 * 100.0 / of as f64
    }
}

fn compute_stats(r: &mut Reader, gap_min: u64) -> Result<Stats> {
    let mut lens = Vec::new();
    let mut contigs = Vec::new();
    let mut comp = Comp::default();
    let mut gaps = 0u64;
    let mut head = Vec::new();
    let mut scan = GapScan::new(gap_min, false);
    loop {
        let more = r.next_streaming(&mut head, |c| {
            // composition per 64 KiB block; blocks without Ns skip the gap scan
            for b in c.chunks(1 << 16) {
                let mut bc = Comp::default();
                seq::composition(b, &mut bc);
                comp.add(&bc);
                scan.feed_counted(b, &bc, &mut contigs);
            }
            Ok(())
        })?;
        if !more {
            break;
        }
        lens.push(scan.finish(&mut contigs));
    }
    gaps += scan.gaps;
    let total: u64 = lens.iter().sum();
    lens.sort_unstable_by(|a, b| b.cmp(a));
    contigs.sort_unstable_by(|a, b| b.cmp(a));
    let sum_sq: u128 = lens.iter().map(|&l| l as u128 * l as u128).sum();
    let ctotal: u64 = contigs.iter().sum();
    Ok(Stats {
        n_seqs: lens.len() as u64,
        total,
        comp,
        min: lens.last().copied().unwrap_or(0),
        max: lens.first().copied().unwrap_or(0),
        n50: nx(&lens, total, 50),
        n90: nx(&lens, total, 90),
        aun: if total > 0 {
            sum_sq as f64 / total as f64
        } else {
            0.0
        },
        contigs: contigs.len() as u64,
        contig_n50: nx(&contigs, ctotal, 50),
        gaps,
    })
}

const STATS_COLS: [&str; 17] = [
    "file",
    "n_seqs",
    "total_bp",
    "gc_pct",
    "n_pct",
    "min_len",
    "max_len",
    "n50",
    "l50",
    "auN",
    "n90",
    "l90",
    "n_contigs",
    "contig_n50",
    "contig_l50",
    "n_gaps",
    "masked_pct",
];

fn stats_row(lab: &str, s: &Stats) -> Vec<String> {
    vec![
        lab.to_string(),
        s.n_seqs.to_string(),
        s.total.to_string(),
        format!("{:.2}", pct(s.comp.gc(), s.comp.acgt())),
        format!("{:.2}", pct(s.comp.n, s.total)),
        s.min.to_string(),
        s.max.to_string(),
        s.n50.0.to_string(),
        s.n50.1.to_string(),
        format!("{:.1}", s.aun),
        s.n90.0.to_string(),
        s.n90.1.to_string(),
        s.contigs.to_string(),
        s.contig_n50.0.to_string(),
        s.contig_n50.1.to_string(),
        s.gaps.to_string(),
        format!("{:.2}", pct(s.comp.lower, s.total)),
    ]
}

pub fn stats(ctx: &Ctx, a: &StatsArgs) -> Result<()> {
    let mut rows = Vec::new();
    let mut out = ctx.out()?;
    if !a.transpose {
        out.put(STATS_COLS.join("\t").as_bytes())?;
        out.byte(b'\n')?;
    }
    ctx.each_input(&a.input.files, |lab, _, r| {
        let s = compute_stats(r, a.gap)?;
        let row = stats_row(lab, &s);
        if a.transpose {
            rows.push(row);
        } else {
            out.put(row.join("\t").as_bytes())?;
            out.byte(b'\n')?;
            out.flush()?;
        }
        Ok(())
    })?;
    if a.transpose {
        for (i, name) in STATS_COLS.iter().enumerate() {
            let line: Vec<&str> = std::iter::once(*name)
                .chain(rows.iter().map(|r| r[i].as_str()))
                .collect();
            out.put(line.join("\t").as_bytes())?;
            out.byte(b'\n')?;
        }
    }
    Ok(out.finish()?)
}

pub fn gc(ctx: &Ctx, a: &PerRecordArgs) -> Result<()> {
    let show = a.with_filename || a.input.files.len() > 1;
    let mut out = ctx.out()?;
    let mut head = Vec::new();
    ctx.each_input(&a.input.files, |lab, _, r| {
        loop {
            let mut c = Comp::default();
            if !r.next_streaming(&mut head, |s| {
                seq::composition(s, &mut c);
                Ok(())
            })? {
                break;
            }
            label(&mut out, show, lab)?;
            out.put(id_of(&head))?;
            out.byte(b'\t')?;
            if c.acgt() == 0 {
                out.put(b"NA")?;
            } else {
                out.float(c.gc() as f64 / c.acgt() as f64, 4)?;
            }
            out.byte(b'\n')?;
        }
        Ok(())
    })?;
    Ok(out.finish()?)
}

pub fn comp(ctx: &Ctx, a: &PerRecordArgs) -> Result<()> {
    let show = a.with_filename || a.input.files.len() > 1;
    let mut out = ctx.out()?;
    if show {
        out.put(b"file\t")?;
    }
    out.put(b"id\tlength\tA\tC\tG\tT\tN\tother\tgc_pct\tmasked_pct\n")?;
    let mut head = Vec::new();
    ctx.each_input(&a.input.files, |lab, _, r| {
        loop {
            let mut c = Comp::default();
            let mut bytes = 0u64;
            if !r.next_streaming(&mut head, |s| {
                bytes += s.len() as u64;
                seq::composition(s, &mut c);
                Ok(())
            })? {
                break;
            }
            let len = bytes - c.nl;
            label(&mut out, show, lab)?;
            out.put(id_of(&head))?;
            for v in [len, c.a, c.c, c.g, c.t, c.n, len - c.acgt() - c.n] {
                out.byte(b'\t')?;
                out.num(v)?;
            }
            out.byte(b'\t')?;
            out.float(pct(c.gc(), c.acgt()), 2)?;
            out.byte(b'\t')?;
            out.float(pct(c.lower, len), 2)?;
            out.byte(b'\n')?;
        }
        Ok(())
    })?;
    Ok(out.finish()?)
}

pub fn gaps(ctx: &Ctx, a: &GapsArgs) -> Result<()> {
    let mut out = ctx.out()?;
    let mut head = Vec::new();
    let mut sink = Vec::new();
    ctx.each_input(&a.input.files, |_, _, r| {
        let mut scan = GapScan::new(a.min_len, true);
        loop {
            if !r.next_streaming(&mut head, |s| {
                scan.feed(s, &mut sink);
                Ok(())
            })? {
                break;
            }
            scan.finish(&mut sink);
            sink.clear();
            let id = id_of(&head);
            for (s, e) in scan.list.as_mut().unwrap().drain(..) {
                out.put(id)?;
                out.byte(b'\t')?;
                out.num(s)?;
                out.byte(b'\t')?;
                out.num(e)?;
                out.byte(b'\t')?;
                out.num(e - s)?;
                out.byte(b'\n')?;
            }
        }
        Ok(())
    })?;
    Ok(out.finish()?)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn scan(chunks: &[&[u8]], min: u64) -> (Vec<u64>, Vec<(u64, u64)>, u64) {
        let mut g = GapScan::new(min, true);
        let mut c = vec![];
        for ch in chunks {
            g.feed(ch, &mut c);
        }
        let len = g.finish(&mut c);
        (c, g.list.unwrap(), len)
    }

    #[test]
    fn gaps_across_lines_and_chunks() {
        let (c, l, n) = scan(&[b"ACGTNN\nNNAC", b"GTnn\n", b"nA"], 1);
        assert_eq!(n, 16);
        assert_eq!(c, vec![4, 4, 1]);
        assert_eq!(l, vec![(4, 8), (12, 15)]);
        // short gaps below the minimum stay inside the contig
        let (c, l, _) = scan(&[b"ACGTNN\nNNAC", b"GTnn\n", b"nA"], 4);
        assert_eq!(c, vec![4, 8]);
        assert_eq!(l, vec![(4, 8)]);
        let (c, l, n) = scan(&[b"NNNACGNNN"], 1);
        assert_eq!((c, l, n), (vec![3], vec![(0, 3), (6, 9)], 9));
    }

    #[test]
    fn nx_values() {
        let v = vec![80, 70, 50, 40, 30, 20, 10];
        let t: u64 = v.iter().sum();
        assert_eq!(nx(&v, t, 50), (70, 2));
        assert_eq!(nx(&v, t, 90), (30, 5));
        assert_eq!(nx(&[], 0, 50), (0, 0));
    }
}
