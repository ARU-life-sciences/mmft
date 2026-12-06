//! Reports: len, names, num, n50, stats, gc, comp, gaps.

use super::{Ctx, Files};
use crate::io::fai;
use crate::io::fasta::id_of;
use crate::io::input;
use crate::io::input::Inputs;
use crate::io::output::Out;
use crate::io::scan::{self, Want};
use crate::qual::Qual;
use crate::seq::{self, Comp};
use anyhow::Result;
use clap::Args;
use std::io::{Read, Write};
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
#[command(
    after_help = "For FASTQ, the last three columns are the share of bases with quality \
at least 20 and at least 30, and the mean quality: the Phred score of the bases' mean error \
probability, as seqkit stats -a reports them (Q20(%), Q30(%), AvgQual). Qualities are \
Phred+33. They are NA for FASTA.

Examples:
  mmft stats asm.fa.gz
  mmft stats -T reads_1.fq.gz reads_2.fq.gz    one metric per line, a column per file"
)]
pub struct StatsArgs {
    #[command(flatten)]
    pub input: Files,
    /// Shortest run of Ns that counts as a gap (splits contigs). A protein
    /// file (its first 64 kb of sequence mostly letters other than A, C, G,
    /// T, N) has no gaps: an N there is asparagine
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
pub(crate) fn lengths<F>(ctx: &Ctx, path: Option<&Path>, mut f: F) -> Result<()>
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
    scan::records(crate::util::dash(path), ctx.threads, Want::default(), |r| {
        f(id_of(r.head), r.head, r.len)
    })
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
        scan::records(
            crate::util::dash(path.as_deref()),
            ctx.threads,
            Want::default(),
            |r| {
                label(&mut out, show, &lab)?;
                out.put(r.head)?;
                out.byte(b'\n')?;
                Ok(())
            },
        )?;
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

/// Splits a record of `len` bases at its N runs of at least `min` (gaps):
/// pushes the non-empty contig lengths, returns the number of gaps.
pub fn contigs_of(len: u64, runs: &[(u64, u64)], min: u64, contigs: &mut Vec<u64>) -> u64 {
    let (mut gaps, mut from) = (0, 0);
    for &(s, e) in runs.iter().filter(|(s, e)| e - s >= min.max(1)) {
        if s > from {
            contigs.push(s - from);
        }
        from = e;
        gaps += 1;
    }
    if len > from {
        contigs.push(len - from);
    }
    gaps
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
    /// FASTQ: the qualities of all bases
    qual: Option<Qual>,
}

fn pct(x: u64, of: u64) -> f64 {
    if of == 0 {
        0.0
    } else {
        x as f64 * 100.0 / of as f64
    }
}

/// Sequence judged for whether an input is protein.
const SNIFF: u64 = 1 << 16;

/// Whether `len` bases with composition `c` are protein: mostly letters
/// other than A, C, G, T and N (whose N is asparagine, not a gap).
/// Nucleotide sequence is that only when it is mostly IUPAC codes.
fn is_protein(len: u64, c: &Comp) -> bool {
    (len - c.acgt() - c.n) * 2 > len
}

/// Whether FASTA file `path` is protein, from its first `SNIFF` bases; None
/// for stdin, which can't be read twice.
fn protein_file(path: Option<&Path>) -> Result<Option<bool>> {
    let Some(p) = path.filter(|p| p.as_os_str() != "-") else {
        return Ok(None);
    };
    let (src, _) = input::open(p, 1)?;
    let mut b = Vec::new();
    src.take(4 * SNIFF).read_to_end(&mut b)?;
    if b.first() != Some(&b'>') {
        return Ok(Some(false));
    }
    let (mut c, mut len) = (Comp::default(), 0u64);
    for line in b.split(|&x| x == b'\n').filter(|l| !l.starts_with(b">")) {
        if len >= SNIFF {
            break;
        }
        let mut lc = Comp::default();
        seq::composition(line, &mut lc);
        len += line.len() as u64 - lc.nl;
        c.add(&lc);
    }
    Ok(Some(is_protein(len, &c)))
}

fn compute_stats(ctx: &Ctx, path: Option<&Path>, gap_min: u64) -> Result<Stats> {
    let mut lens = Vec::new();
    let mut contigs = Vec::new();
    let mut comp = Comp::default();
    let mut gaps = 0u64;
    let mut qual: Option<Qual> = None;
    // a protein file has no gaps, so its N runs aren't even found; stdin
    // holds its first records until it can tell
    let mut protein = protein_file(path)?;
    let want = Want {
        comp: true,
        runs: protein != Some(true),
        lines: false,
        qual: true,
    };
    let (mut held, mut held_comp, mut held_len) = (Vec::new(), Comp::default(), 0u64);
    let mut split = |protein: bool, len: u64, runs: &[(u64, u64)]| {
        let runs = if protein { &[][..] } else { runs };
        gaps += contigs_of(len, runs, gap_min, &mut contigs);
    };
    scan::records(crate::util::dash(path), ctx.threads, want, |r| {
        lens.push(r.len);
        comp.add(r.comp);
        if let Some(q) = &r.qual {
            qual.get_or_insert_with(Qual::default).add(q);
        }
        match protein {
            Some(p) => split(p, r.len, r.runs),
            None => {
                held.push((r.len, r.runs.to_vec()));
                held_comp.add(r.comp);
                held_len += r.len;
                if held_len >= SNIFF {
                    let p = is_protein(held_len, &held_comp);
                    held.drain(..).for_each(|(l, ru)| split(p, l, &ru));
                    protein = Some(p);
                }
            }
        }
        Ok(())
    })?;
    let p = is_protein(held_len, &held_comp);
    held.drain(..).for_each(|(l, ru)| split(p, l, &ru));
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
        qual,
    })
}

const STATS_COLS: [&str; 20] = [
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
    "q20_pct",
    "q30_pct",
    "mean_qual",
];

fn stats_row(lab: &str, s: &Stats) -> Vec<String> {
    let mut row = vec![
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
    ];
    // FASTQ only: the share of bases at Q20 and Q30 or better, and the
    // mean quality (of the mean error probability), as seqkit stats -a
    let q = s.qual.filter(|q| q.bases > 0);
    let na = || "NA".to_string();
    row.push(q.map_or_else(na, |q| format!("{:.2}", pct(q.q20, q.bases))));
    row.push(q.map_or_else(na, |q| format!("{:.2}", pct(q.q30, q.bases))));
    row.push(
        q.and_then(|q| q.mean())
            .map_or_else(na, |m| format!("{m:.2}")),
    );
    row
}

pub fn stats(ctx: &Ctx, a: &StatsArgs) -> Result<()> {
    let mut rows = Vec::new();
    let mut out = ctx.out()?;
    if !a.transpose {
        out.put(STATS_COLS.join("\t").as_bytes())?;
        out.byte(b'\n')?;
    }
    ctx.each_path(&a.input.files, |lab, path| {
        let s = compute_stats(ctx, path, a.gap)?;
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

const COMP: Want = Want {
    comp: true,
    runs: false,
    lines: false,
    qual: false,
};

pub fn gc(ctx: &Ctx, a: &PerRecordArgs) -> Result<()> {
    let show = a.with_filename || a.input.files.len() > 1;
    let mut out = ctx.out()?;
    ctx.each_path(&a.input.files, |lab, path| {
        scan::records(crate::util::dash(path), ctx.threads, COMP, |r| {
            let c = r.comp;
            label(&mut out, show, lab)?;
            out.put(id_of(r.head))?;
            out.byte(b'\t')?;
            if c.acgt() == 0 {
                out.put(b"NA")?;
            } else {
                out.float(c.gc() as f64 / c.acgt() as f64, 4)?;
            }
            out.byte(b'\n')?;
            Ok(())
        })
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
    ctx.each_path(&a.input.files, |lab, path| {
        scan::records(crate::util::dash(path), ctx.threads, COMP, |r| {
            let (c, len) = (r.comp, r.len);
            label(&mut out, show, lab)?;
            out.put(id_of(r.head))?;
            for v in [len, c.a, c.c, c.g, c.t, c.n, len - c.acgt() - c.n] {
                out.byte(b'\t')?;
                out.num(v)?;
            }
            out.byte(b'\t')?;
            out.float(pct(c.gc(), c.acgt()), 2)?;
            out.byte(b'\t')?;
            out.float(pct(c.lower, len), 2)?;
            out.byte(b'\n')?;
            Ok(())
        })
    })?;
    Ok(out.finish()?)
}

pub fn gaps(ctx: &Ctx, a: &GapsArgs) -> Result<()> {
    let mut out = ctx.out()?;
    let want = Want {
        comp: false,
        runs: true,
        lines: false,
        qual: false,
    };
    let min = a.min_len.max(1);
    ctx.each_path(&a.input.files, |_, path| {
        scan::records(crate::util::dash(path), ctx.threads, want, |r| {
            let id = id_of(r.head);
            for &(s, e) in r.runs.iter().filter(|(s, e)| e - s >= min) {
                out.put(id)?;
                out.byte(b'\t')?;
                out.num(s)?;
                out.byte(b'\t')?;
                out.num(e)?;
                out.byte(b'\t')?;
                out.num(e - s)?;
                out.byte(b'\n')?;
            }
            Ok(())
        })
    })?;
    Ok(out.finish()?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn contigs_split_at_long_gaps() {
        let mut c = vec![];
        // ACGTNN NNACGTnn nA: runs (4,8) and (12,15) in 16 bases
        let runs = [(4, 8), (12, 15)];
        assert_eq!(contigs_of(16, &runs, 1, &mut c), 2);
        assert_eq!(c, vec![4, 4, 1]);
        c.clear();
        // short gaps below the minimum stay inside the contig
        assert_eq!(contigs_of(16, &runs, 4, &mut c), 1);
        assert_eq!(c, vec![4, 8]);
        c.clear();
        assert_eq!(contigs_of(9, &[(0, 3), (6, 9)], 1, &mut c), 2);
        assert_eq!(c, vec![3]);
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
