//! Sequence scanning: locate, telomere, skew.

use super::{Ctx, Files};
use crate::io::output::Out;
use crate::seq::{self, Comp};
use anyhow::{bail, Context, Result};
use clap::{Args, ValueEnum};
use memchr::memmem;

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
  mmft locate -p ACGTRYN -s + seqs.fa"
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

enum Matcher {
    Exact(Box<memmem::Finder<'static>>),
    Iupac(regex::bytes::Regex),
}

impl Matcher {
    fn new(p: &[u8]) -> Result<Matcher> {
        if p.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
            return Ok(Matcher::Exact(Box::new(
                memmem::Finder::new(p).into_owned(),
            )));
        }
        let mut re = String::from("(?-u)");
        for &b in p {
            let class = match b {
                b'A' | b'C' | b'G' | b'T' => (b as char).to_string(),
                b'U' => "T".into(),
                b'R' => "[AG]".into(),
                b'Y' => "[CT]".into(),
                b'S' => "[CG]".into(),
                b'W' => "[AT]".into(),
                b'K' => "[GT]".into(),
                b'M' => "[AC]".into(),
                b'B' => "[CGT]".into(),
                b'D' => "[AGT]".into(),
                b'H' => "[ACT]".into(),
                b'V' => "[ACG]".into(),
                b'N' => "[ACGTN]".into(),
                _ => bail!("pattern has a non-IUPAC character {:?}", b as char),
            };
            re.push_str(&class);
        }
        Ok(Matcher::Iupac(regex::bytes::Regex::new(&re)?))
    }

    /// Calls `f` with the start of every (overlapping) hit.
    fn each<F: FnMut(usize)>(&self, s: &[u8], mut f: F) {
        let mut pos = 0;
        match self {
            Matcher::Exact(m) => {
                while let Some(i) = m.find(&s[pos..]) {
                    f(pos + i);
                    pos += i + 1;
                }
            }
            Matcher::Iupac(re) => {
                while pos <= s.len() {
                    let Some(m) = re.find_at(s, pos) else { break };
                    f(m.start());
                    pos = m.start() + 1;
                }
            }
        }
    }
}

struct Pattern {
    name: String,
    len: usize,
    plus: Option<Matcher>,
    minus: Option<Matcher>,
}

pub fn locate(ctx: &Ctx, a: &LocateArgs) -> Result<()> {
    let mut pats = Vec::new();
    for p in a.patterns.iter().filter(|p| !p.is_empty()) {
        let up = p.trim().to_ascii_uppercase().into_bytes();
        let rc = seq::revcomp_of(&up);
        let pal = rc == up;
        let plus = a.strand != Strand::Minus;
        let minus = a.strand != Strand::Plus && !(pal && plus);
        pats.push(Pattern {
            name: p.trim().to_string(),
            len: up.len(),
            plus: plus.then(|| Matcher::new(&up)).transpose()?,
            minus: minus.then(|| Matcher::new(&rc)).transpose()?,
        });
    }
    if pats.is_empty() {
        bail!("no patterns given");
    }
    let mut out = ctx.out()?;
    let mut s = Vec::new();
    let mut hits: Vec<(usize, u8)> = Vec::new();
    ctx.each_input(&a.input.files, |_, _, r| {
        while let Some(rec) = r.next()? {
            rec.clean_seq(&mut s);
            s.make_ascii_uppercase();
            let id = rec.id();
            for p in &pats {
                hits.clear();
                if let Some(m) = &p.plus {
                    m.each(&s, |i| hits.push((i, b'+')));
                }
                if let Some(m) = &p.minus {
                    m.each(&s, |i| hits.push((i, b'-')));
                }
                if a.count {
                    out.put(id)?;
                    out.byte(b'\t')?;
                    out.put(p.name.as_bytes())?;
                    out.byte(b'\t')?;
                    out.num(hits.len())?;
                    out.byte(b'\n')?;
                    continue;
                }
                hits.sort_unstable();
                for &(i, st) in &hits {
                    out.put(id)?;
                    out.byte(b'\t')?;
                    out.num(i)?;
                    out.byte(b'\t')?;
                    out.num(i + p.len)?;
                    out.byte(b'\t')?;
                    out.put(p.name.as_bytes())?;
                    out.put(b"\t.\t")?;
                    out.byte(st)?;
                    out.byte(b'\n')?;
                }
            }
        }
        Ok(())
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
    fn matcher_overlapping_and_iupac() {
        let mut v = vec![];
        Matcher::new(b"AA").unwrap().each(b"AAAA", |i| v.push(i));
        assert_eq!(v, vec![0, 1, 2]);
        v.clear();
        Matcher::new(b"GNC")
            .unwrap()
            .each(b"GACGGCGTC", |i| v.push(i));
        assert_eq!(v, vec![0, 3, 6]);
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
