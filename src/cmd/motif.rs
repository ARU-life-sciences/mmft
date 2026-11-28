//! Sequence scanning: locate, telomere, skew.

use super::pieces::{self, Plan};
use super::{Ctx, Files};
use crate::io::output::Out;
use crate::seq::{self, Comp};
use anyhow::{bail, Context, Result};
use clap::{Args, ValueEnum};

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum Strand {
    Both,
    #[value(name = "+")]
    Plus,
    #[value(name = "-")]
    Minus,
}

#[derive(Args, Debug)]
#[command(
    after_help = "Output is BED6: ID, start, end, pattern, '.', strand. Matching ignores \
case (soft-masked bases match) and reports overlapping hits. IUPAC codes in a pattern \
(R, Y, N, ...) match any base they stand for. A palindromic pattern is only reported on '+'.

Examples:
  mmft locate -p GAATTC genome.fa              EcoRI sites
  mmft locate -p TTAGGG,CCCTAA -c asm.fa       counts per sequence
  mmft locate -p ACGTRYN -s + seqs.fa
  mmft locate --circular -p GAATTC plastid.fa   including sites across the origin"
)]
pub struct LocateArgs {
    #[command(flatten)]
    pub input: Files,
    /// Pattern(s): repeat or comma-separate
    #[arg(
        short = 'p',
        long = "pattern",
        value_name = "SEQ",
        value_delimiter = ',',
        required = true
    )]
    pub patterns: Vec<String>,
    /// Strand(s) to search
    #[arg(
        short = 's',
        long,
        value_enum,
        default_value = "both",
        allow_hyphen_values = true
    )]
    pub strand: Strand,
    /// Print counts per sequence and pattern (ID, pattern, hits) instead of BED
    #[arg(short = 'c', long)]
    pub count: bool,
    /// Sequences are circular: also find hits across the origin (their BED end is
    /// past the sequence length)
    #[arg(long)]
    pub circular: bool,
}

#[derive(Args, Debug)]
pub struct TelomereArgs {
    #[command(flatten)]
    pub input: Files,
    /// Telomere repeat unit (e.g. TTAGGG); default: try a set of known motifs
    #[arg(short = 'm', long, value_name = "MOTIF")]
    pub motif: Option<String>,
    /// Bases from each end to search
    #[arg(short = 'w', long, value_name = "N", default_value_t = 10_000)]
    pub window: usize,
    /// Minimum consecutive repeat units to report
    #[arg(long, value_name = "N", default_value_t = 3)]
    pub min_repeats: usize,
}

#[derive(Args, Debug)]
pub struct SkewArgs {
    #[command(flatten)]
    pub input: Files,
    /// Window size in bases
    #[arg(short = 'w', long, value_name = "N", default_value_t = 1000)]
    pub window: usize,
}

/// A pattern as one IUPAC class set per position, matching the base
/// classes of `seq::strip_classify` (A=1 C=2 G=4 T=8 N=16).
pub(crate) fn classes(p: &[u8]) -> Result<Vec<u8>> {
    p.iter()
        .map(|&b| {
            Ok(match b {
                b'A' => 1,
                b'C' => 2,
                b'G' => 4,
                b'T' | b'U' => 8,
                b'R' => 1 | 4,
                b'Y' => 2 | 8,
                b'S' => 2 | 4,
                b'W' => 1 | 8,
                b'K' => 4 | 8,
                b'M' => 1 | 2,
                b'B' => 2 | 4 | 8,
                b'D' => 1 | 4 | 8,
                b'H' => 1 | 2 | 8,
                b'V' => 1 | 2 | 4,
                b'N' => 1 | 2 | 4 | 8 | 16,
                _ => bail!("pattern has a non-IUPAC character {:?}", b as char),
            })
        })
        .collect()
}

struct Pattern {
    name: String,
    len: usize,
}

pub fn locate(ctx: &Ctx, a: &LocateArgs) -> Result<()> {
    let mut pats = Vec::new();
    // every strand of every pattern is one class pattern for the scanner
    let mut scan_pats: Vec<Vec<u8>> = Vec::new();
    let mut owner: Vec<(usize, u8)> = Vec::new();
    for p in a.patterns.iter().filter(|p| !p.is_empty()) {
        let up = p.trim().to_ascii_uppercase().into_bytes();
        let rc = seq::revcomp_of(&up);
        let pal = rc == up;
        let plus = a.strand != Strand::Minus;
        let minus = a.strand != Strand::Plus && !(pal && plus);
        let pi = pats.len();
        if plus {
            scan_pats.push(classes(&up)?);
            owner.push((pi, b'+'));
        }
        if minus {
            scan_pats.push(classes(&rc)?);
            owner.push((pi, b'-'));
        }
        pats.push(Pattern {
            name: p.trim().to_string(),
            len: up.len(),
        });
    }
    if pats.is_empty() {
        bail!("no patterns given");
    }
    let longest = scan_pats.iter().map(|p| p.len()).max().unwrap_or(0);
    let lens: Vec<usize> = scan_pats.iter().map(|p| p.len()).collect();
    let mut out = ctx.out()?;
    let np = pats.len();
    // per record: hits (or counts) per pattern, and bases so far
    let mut hits: Vec<Vec<(i64, u8)>> = vec![Vec::new(); np];
    let mut counts = vec![0usize; np];
    let mut offset = 0i64;
    let plan = Plan {
        before: longest.saturating_sub(1),
        ..Plan::default()
    };
    let keep = longest.saturating_sub(1);
    // (circular) classes of the record's first and last `keep` bases
    let mut ends: (Vec<u8>, Vec<u8>) = Default::default();
    ctx.each_input(&a.input.files, |_, _, r| {
        pieces::run(
            r,
            ctx.threads,
            plan,
            |rec| Some((rec.id().to_vec(), 0)),
            Vec::new,
            |s: &mut Vec<u8>, v| {
                let mut head = Vec::new();
                if a.circular && v.piece.first() {
                    first_classes(v.raw, keep, &mut head);
                }
                // classes of the piece after those of its context, a cache-
                // sized block at a time, keeping the last `longest - 1` so
                // hits across blocks are found; positions are relative to
                // the piece's first base
                let mut found: Vec<(usize, i64, u8)> = Vec::new();
                let mut cnt = vec![0usize; np];
                s.clear();
                seq::strip_classify(v.before, s);
                let mut base = -(s.len() as i64);
                let mut bases = 0u64;
                for w in v.raw.chunks(seq::PIECE) {
                    let keep = longest.saturating_sub(1);
                    if s.len() > keep {
                        let drop = s.len() - keep;
                        s.drain(..drop);
                        base += drop as i64;
                    }
                    let carried = s.len();
                    seq::strip_classify(w, s);
                    let n = s.len();
                    bases += (n - carried) as u64;
                    if n == carried {
                        continue;
                    }
                    s.resize(n + longest + 32, 0);
                    seq::motif_scan(s, n, &scan_pats, |k, j, mut bits| {
                        // hits wholly inside the carried bases were reported
                        // with the previous block or piece
                        let first = (carried + 1).saturating_sub(lens[k]);
                        if j + 32 <= first {
                            return;
                        }
                        if first > j {
                            bits &= !((1u32 << (first - j)) - 1);
                        }
                        let (pi, st) = owner[k];
                        if a.count {
                            cnt[pi] += bits.count_ones() as usize;
                            return;
                        }
                        while bits != 0 {
                            found.push((
                                pi,
                                base + (j + bits.trailing_zeros() as usize) as i64,
                                st,
                            ));
                            bits &= bits - 1;
                        }
                    });
                    s.truncate(n);
                }
                let tail = if a.circular && v.piece.last() {
                    s[s.len().saturating_sub(keep)..].to_vec()
                } else {
                    Vec::new()
                };
                (bases, cnt, found, head, tail)
            },
            |p, (bases, cnt, found, head, tail)| {
                if p.first() {
                    offset = 0;
                    hits.iter_mut().for_each(|h| h.clear());
                    counts.fill(0);
                    ends.0 = head;
                }
                if p.last() {
                    ends.1 = tail;
                }
                for (pi, c) in cnt.into_iter().enumerate() {
                    counts[pi] += c;
                }
                for (pi, at, st) in found {
                    hits[pi].push((offset + at, st));
                }
                offset += bases as i64;
                if !p.last() {
                    return Ok(());
                }
                if a.circular && keep > 0 && offset > 0 {
                    // hits that start in the last bases and run on into the first
                    let (head, tail) = (&ends.0, &ends.1);
                    let t = tail.len();
                    let mut j = Vec::with_capacity(t + head.len() + longest + 32);
                    j.extend_from_slice(tail);
                    // a sequence shorter than the motif: round as often as needed
                    for i in 0..keep.max(head.len()) {
                        j.push(head[i % head.len()]);
                    }
                    let n = j.len();
                    j.resize(n + longest + 32, 0);
                    seq::motif_scan(&j, n, &scan_pats, |k, at, mut bits| {
                        while bits != 0 {
                            let i = at + bits.trailing_zeros() as usize;
                            bits &= bits - 1;
                            if i < t && i + lens[k] > t {
                                let (pi, st) = owner[k];
                                counts[pi] += 1;
                                if !a.count {
                                    hits[pi].push((offset - t as i64 + i as i64, st));
                                }
                            }
                        }
                    });
                }
                let id = &p.meta.head;
                for (pi, pat) in pats.iter().enumerate() {
                    if a.count {
                        out.put(id)?;
                        out.byte(b'\t')?;
                        out.put(pat.name.as_bytes())?;
                        out.byte(b'\t')?;
                        out.num(counts[pi])?;
                        out.byte(b'\n')?;
                        continue;
                    }
                    let h = &mut hits[pi];
                    h.sort_unstable();
                    for &(i, st) in h.iter() {
                        out.put(id)?;
                        out.byte(b'\t')?;
                        out.num(i)?;
                        out.byte(b'\t')?;
                        out.num(i + pat.len as i64)?;
                        out.byte(b'\t')?;
                        out.put(pat.name.as_bytes())?;
                        out.put(b"\t.\t")?;
                        out.byte(st)?;
                        out.byte(b'\n')?;
                    }
                }
                Ok(())
            },
        )
    })?;
    Ok(out.finish()?)
}

// Canonical telomeric repeat units seen across eukaryotes. Without --motif,
// each (and its reverse complement) is tried at both ends of every
// sequence, and the longest tandem run is reported.
const DEFAULT_MOTIFS: &[(&str, &str)] = &[
    ("vertebrate/metazoan", "TTAGGG"),
    ("plant (Arabidopsis-type)", "TTTAGGG"),
    ("insect", "TTAGG"),
    ("nematode (C. elegans)", "TTAGGC"),
    ("ciliate", "TTGGGG"),
];

/// Base classes (`seq::strip_classify`) of the first `n` bases of a raw sequence.
fn first_classes(raw: &[u8], n: usize, out: &mut Vec<u8>) {
    let mut take = (n + n / 16 + 64).min(raw.len());
    loop {
        out.clear();
        seq::strip_classify(&raw[..take], out);
        if out.len() >= n || take == raw.len() {
            break;
        }
        take = (take * 2).min(raw.len());
    }
    out.truncate(n);
}

/// First `n` bases of a raw (multi-line) sequence.
fn head_bases(raw: &[u8], n: usize, out: &mut Vec<u8>) {
    out.clear();
    let mut take = (n + n / 16 + 64).min(raw.len());
    loop {
        out.clear();
        seq::strip_newlines(&raw[..take], out);
        if out.len() >= n || take == raw.len() {
            break;
        }
        take = (take * 2).min(raw.len());
    }
    out.truncate(n);
}

/// Last `n` bases of a raw (multi-line) sequence.
fn tail_bases(raw: &[u8], n: usize, out: &mut Vec<u8>) {
    let mut take = (n + n / 16 + 64).min(raw.len());
    loop {
        out.clear();
        seq::strip_newlines(&raw[raw.len() - take..], out);
        if out.len() >= n || take == raw.len() {
            break;
        }
        take = (take * 2).min(raw.len());
    }
    if out.len() > n {
        out.drain(..out.len() - n);
    }
}

/// Longest run of consecutive copies of `motif` in `seq`, over all phases.
fn longest_tandem_run(seq: &[u8], motif: &[u8]) -> usize {
    let m = motif.len();
    if m == 0 || seq.len() < m {
        return 0;
    }
    let mut best = 0;
    for phase in 0..m {
        let mut run = 0;
        let mut i = phase;
        while i + m <= seq.len() {
            if &seq[i..i + m] == motif {
                run += 1;
                best = best.max(run);
            } else {
                run = 0;
            }
            i += m;
        }
    }
    best
}

pub fn telomere(ctx: &Ctx, a: &TelomereArgs) -> Result<()> {
    let cands: Vec<(String, Vec<u8>, Vec<u8>)> = match &a.motif {
        Some(m) => {
            let up = m.to_ascii_uppercase().into_bytes();
            if up.is_empty() {
                bail!("empty motif");
            }
            vec![(m.to_ascii_uppercase(), seq::revcomp_of(&up), up)]
        }
        None => DEFAULT_MOTIFS
            .iter()
            .map(|(name, m)| {
                (
                    name.to_string(),
                    seq::revcomp_of(m.as_bytes()),
                    m.as_bytes().to_vec(),
                )
            })
            .collect(),
    };
    let best = |w: &[u8]| -> (String, usize) {
        let mut b = (String::new(), 0);
        for (name, rc, fwd) in &cands {
            let f = longest_tandem_run(w, fwd);
            if f > b.1 {
                b = (name.clone(), f);
            }
            let r = longest_tandem_run(w, rc);
            if r > b.1 {
                b = (format!("{name} (rc)"), r);
            }
        }
        b
    };
    let mut out = ctx.out()?;
    out.put(b"file\tid\tstart_motif\tstart_repeats\tend_motif\tend_repeats\n")?;
    let (mut h, mut t) = (Vec::new(), Vec::new());
    ctx.each_input(&a.input.files, |lab, _, r| {
        while let Some(rec) = r.next()? {
            head_bases(rec.seq, a.window, &mut h);
            tail_bases(rec.seq, a.window, &mut t);
            h.make_ascii_uppercase();
            t.make_ascii_uppercase();
            out.put(lab.as_bytes())?;
            out.byte(b'\t')?;
            out.put(rec.id())?;
            for (name, n) in [best(&h), best(&t)] {
                if n >= a.min_repeats {
                    out.byte(b'\t')?;
                    out.put(name.as_bytes())?;
                    out.byte(b'\t')?;
                    out.num(n)?;
                } else {
                    out.put(b"\tnone\t0")?;
                }
            }
            out.byte(b'\n')?;
        }
        Ok(())
    })?;
    Ok(out.finish()?)
}

pub fn skew(ctx: &Ctx, a: &SkewArgs) -> Result<()> {
    if a.window == 0 {
        bail!("window size must be greater than zero");
    }
    let mut out = ctx.out()?;
    out.put(b"file\tid\tstart\tend\tgc_skew\tcumulative_skew\n")?;
    let mut s = Vec::new();
    ctx.each_input(&a.input.files, |lab, _, r| {
        while let Some(rec) = r.next()? {
            rec.clean_seq(&mut s);
            let mut cum = 0f64;
            for (k, w) in s.chunks(a.window).enumerate() {
                let mut c = Comp::default();
                seq::composition(w, &mut c);
                let skew = if c.g + c.c > 0 {
                    (c.g as f64 - c.c as f64) / (c.g + c.c) as f64
                } else {
                    0.0
                };
                cum += skew;
                let start = k * a.window + 1;
                write_skew(
                    &mut out,
                    lab,
                    rec.id(),
                    start,
                    start + w.len() - 1,
                    skew,
                    cum,
                )?;
            }
        }
        Ok(())
    })
    .context("skew")?;
    Ok(out.finish()?)
}

fn write_skew(
    out: &mut Out,
    lab: &str,
    id: &[u8],
    start: usize,
    end: usize,
    skew: f64,
    cum: f64,
) -> std::io::Result<()> {
    out.put(lab.as_bytes())?;
    out.byte(b'\t')?;
    out.put(id)?;
    out.byte(b'\t')?;
    out.num(start)?;
    out.byte(b'\t')?;
    out.num(end)?;
    out.byte(b'\t')?;
    out.float(skew, 4)?;
    out.byte(b'\t')?;
    out.float(cum, 4)?;
    out.byte(b'\n')
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn classes_overlapping_and_iupac() {
        let hits = |pat: &[u8], s: &[u8]| {
            let mut cls = Vec::new();
            seq::strip_classify(s, &mut cls);
            let n = cls.len();
            cls.resize(n + 64, 0);
            let mut v = vec![];
            seq::motif_scan(&cls, n, &[classes(pat).unwrap()], |_, j, mut b| {
                while b != 0 {
                    v.push(j + b.trailing_zeros() as usize);
                    b &= b - 1;
                }
            });
            v
        };
        assert_eq!(hits(b"AA", b"AAaA"), vec![0, 1, 2]);
        assert_eq!(hits(b"GNC", b"GACGGCGTC"), vec![0, 3, 6]);
        // N in a pattern matches N in the sequence; U matches T
        assert_eq!(hits(b"ANT", b"ANTA\nUT"), vec![0]);
        assert_eq!(hits(b"UU", b"TTU"), vec![0]);
        assert!(classes(b"AXG").is_err());
    }

    #[test]
    fn ends() {
        let raw = b"ACGT\nACGT\nAC\n";
        let mut o = vec![];
        head_bases(raw, 6, &mut o);
        assert_eq!(o, b"ACGTAC");
        tail_bases(raw, 6, &mut o);
        assert_eq!(o, b"ACGTAC");
        tail_bases(raw, 100, &mut o);
        assert_eq!(o, b"ACGTACGTAC");
    }
}
