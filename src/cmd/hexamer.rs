//! `mmft hextable` and `mmft hexamer`: likely coding segments from
//! composition-normalised hexamer tables. A port of Richard Durbin's hexamer
//! (<https://github.com/richarddurbin/hexamer>, MIT; see LICENSE-hexamer),
//! with its bugs fixed.
//!
//! `hextable` counts the in-frame hexamers (pairs of adjacent codons) of a
//! set of coding sequences and scores each as log2 of its count over the
//! mean count of the hexamers with the same base composition, so that base
//! composition alone carries no signal; a hexamer with a stop codon scores
//! -100. `hexamer` adds those scores up along each of the six frames of a
//! sequence and reports the maximal-scoring segments.

use super::{Ctx, Files};
use crate::io::fasta::id_of;
use crate::seq;
use crate::translate::TABLES;
use anyhow::{bail, Context, Result};
use clap::Args;
use std::collections::{BTreeMap, VecDeque};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::Arc;

const HEXTABLE_HELP: &str = "\
The training sequences are coding sequences in frame (CDS from their first base, as `mmft \
features -G genome.fa annot.gff3` writes them). Each sequence's in-frame hexamers (codons 1-2, \
2-3, ...) are counted, the last codon (the stop) left out, from a prior of 1 for each of the \
4,096 hexamers. A hexamer scores log2 of its count over the mean count of the hexamers with \
the same base composition, so that composition alone (GC, base mix) carries no signal and only \
the order of bases does; a hexamer containing a stop codon of the genetic code scores -100. \
With -2 the score is instead log2 of a hexamer's frequency in the training sequences over its \
frequency in FILE. With -n (for `hexamer -n`) hexamers are counted at every position and stops \
get no penalty.

The table goes to stdout (or -o): 4,096 numbers, 16 per line, as Durbin's hextable writes them \
with -o, so either program reads the other's tables. stderr reports how informative the table \
is and scores each training sequence (or those of -s FILE) in frame: coding sequences should \
almost all score above 0. One far below 0 has in-frame stops (-100 each): a pseudogene (NCBI's \
GFF3 gives them CDS lines, marked pseudo=true), a CDS partial at its 5' end, or one out of \
frame; such sequences are better left out. All the isoforms of a gene count its shared exons \
several times, so one transcript per gene is the cleaner set; a few hundred genes make nearly \
as good a table as thousands. A -2 table against \
non-coding sequence (introns, intergenic) gives purer segments than a composition table. \
docs/hexamer.md in mmft's repository has the details and an evaluation on C. elegans.

Fixed from hextable: -2 works (hextable crashed); there is no limit of 1,000 sequences; a \
hexamer with a base other than ACGT is left out (hextable stopped reading at an N or IUPAC \
code, or a CRLF line end, dropping the rest without a word); -n counts every position (hextable \
counted codon pairs, a third of the data, though hexamer -n scans every position); the report \
gives bits per codon (hextable printed half of it as bits per triplet).

Examples:
  mmft features -G genome.fa annot.gff3 > cds.fa
  mmft hextable cds.fa > species.hex             composition-normalised table
  mmft hextable -2 introns.fa cds.fa > llr.hex   coding against intron hexamers
  mmft hextable --code 2 mito_cds.fa > mt.hex    stops of the vertebrate mitochondrial code";

const HEXAMER_HELP: &str = "\
In each of the six frames the scores of successive hexamers (one per codon) are added up and \
every maximal-scoring segment over -T bits is reported: a stretch no extension or trimming of \
which scores higher, found exactly (Ruzzo and Tompa's algorithm) from the table's values added \
exactly. Bases other than ACGT end segments. Output is GFF3 sorted by position: source \
'hexamer', type the -F name (default the table's file name), the segment's score in bits, \
strand, phase 0 (with -n '.'). A segment covers every base of its hexamers, so on its strand it \
starts at the first base of a codon and is a whole number of codons long. -S gives one line per \
sequence instead: length, number of segments and bases covered by any.

Choosing -T: on C. elegans chromosome V, with a table from the other chromosomes, 20 bits found \
83% of the coding bases and 78% of the exons of 100 bp or more, but under half the bases \
covered were annotated CDS: segments also lay over coding sequence on its other strand, in \
introns and pseudogenes, and between genes (chance, judged on the chromosome reversed, was 5% \
of the segments); 40 bits found 53% of the coding bases, \
two-thirds of what it covered being CDS. Coding sequence also scores on its other strand: \
where segments on the two strands overlap, the higher-scoring one is usually on the right \
strand (84% of the wrong-strand segments there were outscored). docs/hexamer.md in mmft's \
repository has the evaluation.

--best keeps one segment per region: from the highest score down, a segment is dropped if one \
already kept shares at least half of the shorter of the two, on either strand and in any frame. \
On chromosome V at 20 bits it kept 39,763 of the 68,989 segments and found 81% of the coding \
bases instead of 83% (72% of the exons instead of 78%), while segments mostly in a CDS but on \
the wrong strand or frame fell from 21% to 6%. Use it to call the strand and frame of coding \
regions or to count them; leave it off to measure how much sequence looks coding.

Fixed from Durbin's hexamer: scores are added exactly (hexamer keeps single-precision running \
sums along each frame, which drift: on a 592 Mb fish genome half its segments 1-5 Mb along a \
strand are off by more than a bit, and past 5 Mb 40% printed over 20 bits score 20 or less); \
the segments are the exact maximal ones \
(hexamer's rule misses some, 2 of 85 on its own example); the middle base of an odd-length \
sequence is complemented on the reverse strand (hexamer left it, so scores around it were \
wrong); N and other non-ACGT bases break segments (hexamer read N as C and stopped reading, \
silently, at any other code, a CRLF line end or an empty sequence); coordinates take in the \
last codon (hexamer's ends were 2 bp short on the forward strand, starts 2 bp late on the \
reverse); the output is valid GFF3 with 9 columns; -S counts each covered base once (hexamer \
summed over frames, past the sequence length). The default -T is 20, hexamer's README \
threshold; hexamer's own default, 0, reports every positive stretch.

--classic writes hexamer's output byte for byte instead (8 columns, its segment rule, \
single-precision sums, N read as C, its coordinates and order, -S as its sum over frames), with \
only the middle-base and input-reading bugs fixed: for comparison with earlier results.

Examples:
  mmft hexamer worm.hex genome.fa > coding.gff3        segments over 20 bits
  mmft hexamer -T 40 -F coding worm.hex asm.fa.gz      stricter, type 'coding'
  mmft hexamer -S worm.hex contigs.fa                  bases covered per sequence
  mmft hexamer --classic -T 20 worm.hex AH6.dna        as Durbin's hexamer writes it";

#[derive(Args, Debug)]
#[command(after_help = HEXTABLE_HELP)]
pub struct HextableArgs {
    /// Coding sequences in frame (FASTA/FASTQ or GenBank/EMBL; plain, gzip, BGZF). None or '-' reads stdin
    #[arg(value_name = "CODING")]
    pub files: Vec<PathBuf>,
    /// Log-likelihood ratio against the hexamers of FILE (e.g. non-coding sequence), not composition
    #[arg(short = '2', long = "background", value_name = "FILE")]
    pub background: Option<PathBuf>,
    /// Score the sequences of FILE in the report, instead of the training sequences
    #[arg(short = 's', long = "score", value_name = "FILE")]
    pub score: Option<PathBuf>,
    /// Non-coding: count hexamers at every position, no stop-codon penalty (for hexamer -n)
    #[arg(short = 'n', long)]
    pub noncoding: bool,
    /// NCBI genetic code whose stop codons score -100
    #[arg(long, value_name = "ID", default_value_t = 1)]
    pub code: u8,
}

#[derive(Args, Debug)]
#[command(after_help = HEXAMER_HELP)]
pub struct HexamerArgs {
    /// Hexamer table, from `mmft hextable` (or Durbin's hextable -o)
    #[arg(value_name = "TABLE")]
    pub table: PathBuf,
    #[command(flatten)]
    pub input: Files,
    /// Report segments scoring more than this many bits
    #[arg(
        short = 'T',
        long,
        value_name = "BITS",
        default_value_t = 20.0,
        allow_negative_numbers = true
    )]
    pub threshold: f64,
    /// GFF type (column 3) [default: the table's file name]
    #[arg(short = 'F', long, value_name = "NAME")]
    pub feature: Option<String>,
    /// Non-coding table (hextable -n): score every position, not codon steps; phase '.'
    #[arg(short = 'n', long)]
    pub noncoding: bool,
    /// One line per sequence (length, segments, bases covered) instead of the segments
    #[arg(short = 'S', long)]
    pub summary: bool,
    /// Keep only the best of overlapping segments: from the highest score down, drop a segment
    /// if a kept one overlaps at least half of the shorter (either strand, any frame)
    #[arg(long, conflicts_with = "classic")]
    pub best: bool,
    /// Durbin's hexamer output byte for byte (its segment rule, sums, coordinates, 8 columns)
    #[arg(long)]
    pub classic: bool,
}

/// Number of hexamers: 4^6.
const NHEX: usize = 4096;
/// A base other than A, C, G, T/U.
const BAD: u8 = 4;
/// The score of a hexamer with a stop codon.
const STOP: f32 = -100.0;

/// A, C, G, T/U in either case -> 0..3 (hexamer's codes); anything else BAD.
static CODE: [u8; 256] = {
    let mut t = [BAD; 256];
    let p: [(u8, u8); 5] = [(b'A', 0), (b'C', 1), (b'G', 2), (b'T', 3), (b'U', 3)];
    let mut i = 0;
    while i < p.len() {
        t[p[i].0 as usize] = p[i].1;
        t[(p[i].0 + 32) as usize] = p[i].1;
        i += 1;
    }
    t
};

/// The codes of a raw sequence's bases (line breaks and spaces dropped).
fn codes_of(raw: &[u8], out: &mut Vec<u8>) {
    out.clear();
    seq::strip_non_bases(raw, out);
    for b in out.iter_mut() {
        *b = CODE[*b as usize];
    }
}

// ---------------------------------------------------------------- tables

/// Which codons (hexamer's order: index a*16 + c*4 + g with A=0 C=1 G=2
/// T=3) are stops in NCBI genetic code `id`.
fn stop_codons(id: u8) -> Result<[bool; 64]> {
    let Some(&(_, _, aas)) = TABLES.iter().find(|t| t.0 == id) else {
        let ids: Vec<String> = TABLES.iter().map(|t| t.0.to_string()).collect();
        bail!("unknown genetic code {id}; available: {}", ids.join(", "));
    };
    // TABLES are in TCAG order
    const TCAG: [usize; 4] = [2, 1, 3, 0];
    let mut stops = [false; 64];
    for (i, s) in stops.iter_mut().enumerate() {
        let (a, b, c) = (TCAG[i >> 4], TCAG[(i >> 2) & 3], TCAG[i & 3]);
        *s = aas[a * 16 + b * 4 + c] == b'*';
    }
    Ok(stops)
}

/// Hexamer counts of a set of sequences, from a prior of 1 each.
struct Counts {
    hex: Vec<u64>,
    /// counts, prior included (hextable's nHex)
    total: u64,
    /// first codon of each counted hexamer
    codon: [u64; 64],
    seqs: u64,
    /// hexamers counted (prior not included)
    counted: u64,
    /// hexamers left out for a base other than ACGT
    skipped: u64,
}

impl Counts {
    fn new() -> Counts {
        Counts {
            hex: vec![1; NHEX],
            total: NHEX as u64,
            codon: [0; 64],
            seqs: 0,
            counted: 0,
            skipped: 0,
        }
    }

    fn add(&mut self, codes: &[u8], noncoding: bool) {
        self.seqs += 1;
        each_training_hexamer(codes, noncoding, |h| match h {
            Some(i) => {
                self.hex[i] += 1;
                self.total += 1;
                self.codon[i >> 6] += 1;
                self.counted += 1;
            }
            None => self.skipped += 1,
        });
    }
}

/// The hexamers hextable counts in a sequence: in frame, codons 1-2, 2-3,
/// ..., leaving out the last codon (hextable's `i < len-3`); with
/// `noncoding`, every hexamer. `None` for one with a base other than ACGT.
fn each_training_hexamer(c: &[u8], noncoding: bool, mut f: impl FnMut(Option<usize>)) {
    let step = if noncoding { 1 } else { 3 };
    let more = |p: usize| match noncoding {
        true => p + 6 <= c.len(),
        // hextable's `i < len-3` for the second codon at i = p + 3
        false => p + 6 < c.len(),
    };
    let mut p = 0;
    while more(p) {
        let w = &c[p..p + 6];
        if w.contains(&BAD) {
            f(None);
        } else {
            f(Some(w.iter().fold(0, |i, &b| (i << 2) | b as usize)));
        }
        p += step;
    }
}

/// hextable's composition key: A adds 1111, C 1110, G 1100, T 1000 (its
/// `switch` falls through), one-to-one with base composition.
fn comp_key(mut i: usize) -> usize {
    let mut k = 0;
    for _ in 0..6 {
        k += [1111, 1110, 1100, 1000][i & 3];
        i >>= 2;
    }
    k
}

/// What a table says about its training data, for the report.
struct TableStats {
    /// expected score per codon in the training sequences
    coding: f64,
    /// in shuffled training sequences, or (-2) in the background
    other: f64,
    min: f32,
    max: f32,
    stops: usize,
}

fn is_stop(i: usize, stops: Option<&[bool; 64]>) -> bool {
    stops.is_some_and(|s| s[i & 63] || s[i >> 6])
}

/// hextable's composition-normalised table, in its arithmetic (single
/// precision, its order of sums), so that tables match it to the byte.
fn composition_table(c: &Counts, stops: Option<&[bool; 64]>) -> (Vec<f32>, TableStats) {
    let mut sum = vec![0f32; 10_000];
    let mut n = vec![0u32; 10_000];
    for (i, &h) in c.hex.iter().enumerate() {
        let k = comp_key(i);
        sum[k] += h as f32;
        n[k] += 1;
    }
    for k in 0..sum.len() {
        if n[k] > 0 {
            sum[k] /= n[k] as f32;
        }
    }
    let mut tab = vec![0f32; NHEX];
    let mut st = TableStats {
        coding: 0.0,
        other: 0.0,
        min: 0.0,
        max: 0.0,
        stops: 0,
    };
    for i in 0..NHEX {
        if is_stop(i, stops) {
            tab[i] = STOP;
            st.stops += 1;
            continue;
        }
        let k = comp_key(i);
        let x = c.hex[i] as f32 / sum[k];
        tab[i] = log2(x);
        st.other += tab[i] as f64 * sum[k] as f64 / c.total as f64;
        st.coding += tab[i] as f64 * c.hex[i] as f64 / c.total as f64;
        st.min = st.min.min(tab[i]);
        st.max = st.max.max(tab[i]);
    }
    (tab, st)
}

/// hextable -2: log2 of each hexamer's frequency in `c` over that in `bg`.
fn ratio_table(c: &Counts, bg: &Counts, stops: Option<&[bool; 64]>) -> (Vec<f32>, TableStats) {
    let rat = bg.total as f32 / c.total as f32;
    let mut tab = vec![0f32; NHEX];
    let mut st = TableStats {
        coding: 0.0,
        other: 0.0,
        min: 0.0,
        max: 0.0,
        stops: 0,
    };
    for i in 0..NHEX {
        if is_stop(i, stops) {
            tab[i] = STOP;
            st.stops += 1;
            continue;
        }
        let x = rat * c.hex[i] as f32 / bg.hex[i] as f32;
        tab[i] = log2(x);
        st.coding += tab[i] as f64 * c.hex[i] as f64 / c.total as f64;
        st.other += tab[i] as f64 * bg.hex[i] as f64 / bg.total as f64;
        st.min = st.min.min(tab[i]);
        st.max = st.max.max(tab[i]);
    }
    (tab, st)
}

/// `log(x) / log(2.0)` as hextable computes it: in double, stored as float.
fn log2(x: f32) -> f32 {
    ((x as f64).ln() / std::f64::consts::LN_2) as f32
}

/// A table as hextable -o writes it: 16 per line, " %7.3f" (" %7.1f" for
/// scores at or below -10).
fn format_table(tab: &[f32]) -> Vec<u8> {
    let mut t = Vec::with_capacity(NHEX * 8 + 256);
    for row in tab.chunks(16) {
        for &v in row {
            if v > -10.0 {
                let _ = write!(t, " {v:7.3}");
            } else {
                let _ = write!(t, " {v:7.1}");
            }
        }
        t.push(b'\n');
    }
    t
}

/// A table read from a file: as hexamer reads it (single precision), and
/// exactly as written, in millionths of a bit (hextable writes three
/// decimals), so that segments are summed and compared exactly.
struct Table {
    f32: Vec<f32>,
    micro: Vec<i64>,
}

/// Millionths of a bit per bit.
const MICRO: f64 = 1e6;

fn read_table(path: &Path) -> Result<Table> {
    let text = std::fs::read_to_string(path)
        .with_context(|| format!("can't read the table {}", path.display()))?;
    parse_table(&text, &path.display().to_string())
}

fn parse_table(text: &str, name: &str) -> Result<Table> {
    let mut t = Table {
        f32: Vec::with_capacity(NHEX),
        micro: Vec::with_capacity(NHEX),
    };
    let mut n = 0;
    for w in text.split_ascii_whitespace() {
        n += 1;
        if n > NHEX {
            continue;
        }
        let (Ok(a), Ok(b)) = (w.parse::<f32>(), w.parse::<f64>()) else {
            bail!(
                "{name}: entry {n} is '{w}', not a number; a hexamer table is 4,096 numbers \
                 (from hextable)"
            );
        };
        if !b.is_finite() || b.abs() >= 1e9 {
            bail!("{name}: entry {n} is '{w}', not a hexamer score");
        }
        t.f32.push(a);
        t.micro.push((b * MICRO).round() as i64);
    }
    if n != NHEX {
        bail!("{name} has {n} numbers; a hexamer table has 4,096, one per hexamer (from hextable)");
    }
    Ok(t)
}

// ----------------------------------------------------------- hextable

pub fn hextable(ctx: &Ctx, a: &HextableArgs) -> Result<()> {
    let stops = stop_codons(a.code)?;
    let stops = (!a.noncoding).then_some(&stops);
    let mut train = Counts::new();
    let mut kept: Vec<Vec<u8>> = Vec::new();
    let mut buf = Vec::new();
    ctx.each_input(&a.files, |_, _, r| {
        while let Some(rec) = r.next()? {
            codes_of(rec.raw, &mut buf);
            train.add(&buf, a.noncoding);
            if a.score.is_none() {
                kept.push(buf.clone());
            }
        }
        Ok(())
    })?;
    report_counts("training", &train);
    if train.counted == 0 {
        bail!("no hexamers to count: the training sequences need at least 3 codons each");
    }
    let (tab, st) = match &a.background {
        Some(bg) => {
            let mut b = Counts::new();
            let mut r = ctx.reader(Some(bg))?;
            while let Some(rec) = r
                .next()
                .with_context(|| format!("reading {}", bg.display()))?
            {
                codes_of(rec.raw, &mut buf);
                b.add(&buf, a.noncoding);
            }
            report_counts("background", &b);
            if b.counted == 0 {
                bail!("no hexamers to count in {}", bg.display());
            }
            ratio_table(&train, &b, stops)
        }
        None => composition_table(&train, stops),
    };
    let mut out = ctx.out()?;
    out.put(&format_table(&tab))?;
    out.finish()?;

    let entropy = |counts: &[u64]| {
        let n: u64 = counts.iter().sum();
        let h: f64 = counts
            .iter()
            .filter(|&&c| c > 0)
            .map(|&c| {
                let p = c as f64 / n as f64;
                -p * p.log2()
            })
            .sum();
        h
    };
    let observed: Vec<u64> = train.hex.iter().map(|&c| c - 1).collect();
    mmio::log::detail!(
        "information: {:.3} bits per base in codons, {:.3} in hexamers",
        entropy(&train.codon) / 3.0,
        entropy(&observed) / 6.0
    );
    let stops_note = match (a.noncoding, &a.background) {
        (true, _) => "no stop penalty (-n)".to_string(),
        (false, _) => format!("{} entries with a stop codon of code {}", st.stops, a.code),
    };
    match &a.background {
        Some(_) => mmio::log::step!(
            "log-likelihood table: {:.3} bits per codon in coding, {:.3} in the background; \
             scores {:.2} to {:.2}; {stops_note}",
            st.coding,
            st.other,
            st.min,
            st.max
        ),
        None => mmio::log::step!(
            "hexamer table: {:.3} bits per codon in coding, {:.3} shuffled (stops left out); \
             scores {:.2} to {:.2}; {stops_note}",
            st.coding,
            st.other,
            st.min,
            st.max
        ),
    }

    // the self-test: each sequence scored in frame
    let what = match &a.score {
        Some(f) => {
            let mut r = ctx.reader(Some(f))?;
            while let Some(rec) = r
                .next()
                .with_context(|| format!("reading {}", f.display()))?
            {
                codes_of(rec.raw, &mut buf);
                kept.push(buf.clone());
            }
            f.display().to_string()
        }
        None => "training".to_string(),
    };
    let mut scores = Vec::with_capacity(kept.len());
    let mut hexamers = 0u64;
    for c in &kept {
        let mut s = 0f64;
        each_training_hexamer(c, a.noncoding, |h| {
            if let Some(i) = h {
                s += tab[i] as f64;
                hexamers += 1;
            }
        });
        scores.push(s);
    }
    if scores.is_empty() {
        return Ok(());
    }
    let above = scores.iter().filter(|&&s| s > 0.0).count();
    let sum: f64 = scores.iter().sum();
    let (min, max) = scores
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &s| {
            (lo.min(s), hi.max(s))
        });
    mmio::log::step!(
        "{what} sequences scored in frame: {above} of {} above 0 ({:.1}%), mean {:.2} bits per \
         sequence, {:.3} per codon, from {min:.2} to {max:.2}",
        scores.len(),
        100.0 * above as f64 / scores.len() as f64,
        sum / scores.len() as f64,
        if hexamers > 0 {
            sum / hexamers as f64
        } else {
            0.0
        }
    );
    // hextable's histogram, in bins of 10 bits
    let mut hist = std::collections::BTreeMap::new();
    for &s in &scores {
        *hist
            .entry((s.clamp(-1000.0, 999.0) / 10.0).floor() as i64 * 10)
            .or_insert(0u64) += 1;
    }
    for (bin, n) in hist {
        mmio::log::detail!("  scores {bin} to {}: {n}", bin + 10);
    }
    Ok(())
}

fn report_counts(what: &str, c: &Counts) {
    let skipped = if c.skipped > 0 {
        format!(
            ", {} left out for bases other than ACGT",
            mmio::log::fmt::count(c.skipped)
        )
    } else {
        String::new()
    };
    mmio::log::step!(
        "{what}: {} sequences, {} hexamers counted{skipped}",
        mmio::log::fmt::count(c.seqs),
        mmio::log::fmt::count(c.counted)
    );
}

// ------------------------------------------------------------ scanning

/// Calls `f(m, index, clean)` for each hexamer of one frame of `codes`:
/// those starting at `off`, `off + step`, ... of the forward strand, or
/// with `REV` of the reverse complement; `clean` is false for one with a
/// base other than ACGT (whose index then treats that base as A + its
/// low bits).
#[inline]
fn scan_frame<const REV: bool>(
    codes: &[u8],
    step: usize,
    off: usize,
    mut f: impl FnMut(usize, usize, bool),
) {
    let n = codes.len();
    if n < off + 6 {
        return;
    }
    let get = |q: usize| -> u8 {
        if REV {
            let c = codes[n - 1 - q];
            if c < BAD {
                3 - c
            } else {
                c
            }
        } else {
            codes[q]
        }
    };
    // the window starting at p is clean if p >= clean_from
    let mut clean_from = 0;
    let mut idx = 0usize;
    for q in off..off + 6 {
        let c = get(q);
        if c >= BAD {
            clean_from = q + 1;
        }
        idx = ((idx << 2) | (c & 3) as usize) & 0xfff;
    }
    let (mut p, mut m) = (off, 0);
    loop {
        f(m, idx, p >= clean_from);
        let next = p + step;
        if next + 6 > n {
            break;
        }
        for q in p + 6..next + 6 {
            let c = get(q);
            if c >= BAD {
                clean_from = q + 1;
            }
            idx = ((idx << 2) | (c & 3) as usize) & 0xfff;
        }
        p = next;
        m += 1;
    }
}

const NONE: usize = usize::MAX;

/// A candidate segment of Ruzzo and Tompa's algorithm: elements `a..=b`,
/// the running sum before `a` (`l`) and through `b` (`r`), and the nearest
/// earlier candidate with a smaller `l` (to skip to when searching).
struct Cand {
    a: usize,
    b: usize,
    l: i64,
    r: i64,
    lower: usize,
}

/// All maximal-scoring segments of a stream of scores (Ruzzo and Tompa,
/// 1999), in linear time, keeping those scoring over a threshold. Scores
/// are integers (millionths of a bit), so sums and ties are exact.
/// `flush` between two scores ends every segment (as a score of minus
/// infinity would).
struct Exact {
    st: Vec<Cand>,
    cum: i64,
    thresh: i64,
    /// segments found: (first, last element, score), in order
    out: Vec<(usize, usize, i64)>,
}

impl Exact {
    fn new(thresh: i64) -> Exact {
        Exact {
            st: Vec::new(),
            cum: 0,
            thresh,
            out: Vec::new(),
        }
    }

    fn push(&mut self, m: usize, v: i64) {
        if self.st.is_empty() {
            self.cum = 0;
        }
        let l = self.cum;
        self.cum += v;
        // a segment never starts or ends with a score <= 0
        if v <= 0 {
            return;
        }
        let mut c = Cand {
            a: m,
            b: m,
            l,
            r: self.cum,
            lower: NONE,
        };
        loop {
            // the last candidate whose l is below c's
            let mut j = self.st.len().wrapping_sub(1);
            while j != NONE && self.st[j].l >= c.l {
                j = self.st[j].lower;
            }
            if j == NONE {
                // every candidate so far is final: a later segment can't
                // reach past this one, whose l is below theirs
                self.flush();
                let base = c.l;
                c.l = 0;
                c.r -= base;
                self.cum -= base;
                self.st.push(c);
                return;
            }
            if self.st[j].r >= c.r {
                c.lower = j;
                self.st.push(c);
                return;
            }
            // c extends candidate j: merge, and look again
            c = Cand {
                a: self.st[j].a,
                b: c.b,
                l: self.st[j].l,
                r: c.r,
                lower: NONE,
            };
            self.st.truncate(j);
        }
    }

    fn flush(&mut self) {
        for c in self.st.drain(..) {
            let s = c.r - c.l;
            if s > self.thresh {
                self.out.push((c.a, c.b, s));
            }
        }
    }
}

/// A run of hexamer's prefix sums from one running minimum to the next:
/// where it starts (and its sum there), and its largest sum, at its last
/// position if repeated.
struct Run {
    start: usize,
    low: f32,
    high: f32,
    at: usize,
}

/// hexamer's segments of one frame from its running sums `push`ed in
/// order: those of `processPartial`, without its arrays. A segment starts
/// at a running minimum i (`mins[k] == i`) and ends at the last maximum of
/// all the sums from i on (`maxes[i]`), when that falls before the next
/// running minimum, i.e. when the run's largest sum beats every later sum.
struct Classic {
    runs: Vec<Run>,
    sum: f32,
    m: usize,
}

impl Classic {
    fn new() -> Classic {
        Classic {
            runs: Vec::new(),
            sum: 0.0,
            m: 0,
        }
    }

    /// The next hexamer's score: hexamer's `score += tab[index]`.
    fn push(&mut self, v: f32) {
        self.sum += v;
        let p = self.sum;
        match self.runs.last_mut() {
            Some(r) if p >= r.low => {
                if p >= r.high {
                    r.high = p;
                    r.at = self.m;
                }
            }
            _ => self.runs.push(Run {
                start: self.m,
                low: p,
                high: p,
                at: self.m,
            }),
        }
        self.m += 1;
    }

    /// (start, end, score) of the segments over `thresh`, in order, as
    /// positions in the frame's sums.
    fn segments(&self, thresh: f32) -> Vec<(usize, usize, f32)> {
        let mut best = f32::NEG_INFINITY;
        let mut segs = Vec::new();
        for r in self.runs.iter().rev() {
            if r.high > best {
                let s = r.high - r.low;
                if s > thresh {
                    segs.push((r.start, r.at, s));
                }
                best = r.high;
            }
        }
        segs.reverse();
        segs
    }
}

/// A segment as reported: 1-based inclusive on the forward strand.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Seg {
    start: usize,
    end: usize,
    score: Score,
    reverse: bool,
}

/// A segment's score: hexamer's single-precision sum (--classic), or the
/// exact sum in millionths of a bit.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Score {
    Single(f32),
    Micro(i64),
}

impl std::fmt::Display for Score {
    /// As printf's `%.4f`: four decimals, ties to even (exactly, for
    /// `Micro`)
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match *self {
            Score::Single(s) => write!(f, "{s:.4}"),
            Score::Micro(v) => {
                let a = v.unsigned_abs();
                let (q, r) = (a / 100, a % 100);
                let q = if r > 50 || (r == 50 && q % 2 == 1) {
                    q + 1
                } else {
                    q
                };
                let sign = if v < 0 { "-" } else { "" };
                write!(f, "{sign}{}.{:04}", q / 10_000, q % 10_000)
            }
        }
    }
}

impl Score {
    fn key(&self) -> i64 {
        match *self {
            Score::Single(s) => (s as f64 * MICRO) as i64,
            Score::Micro(v) => v,
        }
    }
}

/// What to find and how to report it.
struct Scan {
    tab: Table,
    step: usize,
    /// hexamer's threshold (--classic), and in millionths of a bit
    thresh: f64,
    thresh_micro: i64,
    classic: bool,
    summary: bool,
    /// keep only the best of overlapping segments
    best: bool,
    feature: String,
}

/// The frames of a sequence in hexamer's order: forward offsets, then
/// reverse.
fn frame_of(k: usize, step: usize) -> (bool, usize) {
    (k >= step, k % step)
}

impl Scan {
    fn frames(&self) -> usize {
        2 * self.step
    }

    /// The segments of frame `k` of a sequence; for --classic also
    /// hexamer's total of their lengths.
    fn frame(&self, codes: &[u8], k: usize, out: &mut Vec<Seg>) -> u64 {
        let (rev, off) = frame_of(k, self.step);
        if rev {
            self.frame_on::<true>(codes, off, out)
        } else {
            self.frame_on::<false>(codes, off, out)
        }
    }

    fn frame_on<const REV: bool>(&self, codes: &[u8], off: usize, out: &mut Vec<Seg>) -> u64 {
        let (n, step) = (codes.len(), self.step);
        if self.classic {
            let mut c = Classic::new();
            scan_frame::<REV>(codes, step, off, |_, i, _| c.push(self.tab.f32[i]));
            let mut total = 0u64;
            for (r, x, s) in c.segments(self.thresh as f32) {
                // hexamer's positions: partial[i] holds the sum through the
                // hexamer starting at i - 3 of the frame
                let (i, mx) = (3 + r * step, 3 + x * step);
                total += (mx - i) as u64;
                let (start, end) = if REV {
                    (n - mx - off, n - i - off)
                } else {
                    (i + off + 1, mx + off + 1)
                };
                out.push(Seg {
                    start,
                    end,
                    score: Score::Single(s),
                    reverse: REV,
                });
            }
            return total;
        }
        let mut e = Exact::new(self.thresh_micro);
        scan_frame::<REV>(codes, step, off, |m, i, clean| {
            if clean {
                e.push(m, self.tab.micro[i]);
            } else {
                e.flush();
            }
        });
        e.flush();
        for (a, b, s) in e.out {
            // every base of hexamers a..=b of the strand
            let (first, last) = (off + a * step, off + b * step + 5);
            let (start, end) = if REV {
                (n - last, n - first)
            } else {
                (first + 1, last + 1)
            };
            out.push(Seg {
                start,
                end,
                score: Score::Micro(s),
                reverse: REV,
            });
        }
        0
    }

    /// Writes a sequence's segments (all frames, in hexamer's frame order),
    /// or its summary line, to `t`.
    fn write(
        &self,
        id: &[u8],
        len: usize,
        segs: &mut Vec<Seg>,
        total: u64,
        t: &mut Vec<u8>,
    ) -> Tally {
        if self.best {
            best_only(segs);
        }
        let mut tally = Tally {
            seqs: 1,
            bases: len as u64,
            segs: segs.len() as u64,
            covered: total,
        };
        if self.classic {
            if self.summary {
                t.extend_from_slice(id);
                let _ = writeln!(t, "\t{len}\t{total}");
                return tally;
            }
            let frame = if self.step == 3 { '0' } else { '.' };
            for s in segs.iter() {
                t.extend_from_slice(id);
                let _ = writeln!(
                    t,
                    "\thexamer\t{}\t{}\t{}\t{}\t{}\t{frame}",
                    self.feature,
                    s.start,
                    s.end,
                    s.score,
                    if s.reverse { '-' } else { '+' }
                );
            }
            return tally;
        }
        segs.sort_unstable_by(|a, b| {
            (a.start, a.end, a.reverse)
                .cmp(&(b.start, b.end, b.reverse))
                .then(a.score.key().cmp(&b.score.key()))
        });
        // bases in at least one segment
        let mut covered = 0u64;
        let mut reach = 0usize;
        for s in segs.iter() {
            if s.end > reach {
                covered += (s.end - s.start.max(reach + 1) + 1) as u64;
                reach = s.end;
            }
        }
        tally.covered = covered;
        if self.summary {
            t.extend_from_slice(id);
            let pct = if len > 0 {
                100.0 * covered as f64 / len as f64
            } else {
                0.0
            };
            let _ = writeln!(t, "\t{len}\t{}\t{covered}\t{pct:.2}", segs.len());
            return tally;
        }
        let phase = if self.step == 3 { '0' } else { '.' };
        let mut seqid = Vec::with_capacity(id.len());
        gff_escape(id, &mut seqid);
        for s in segs.iter() {
            t.extend_from_slice(&seqid);
            let _ = writeln!(
                t,
                "\thexamer\t{}\t{}\t{}\t{}\t{}\t{phase}\t.",
                self.feature,
                s.start,
                s.end,
                s.score,
                if s.reverse { '-' } else { '+' }
            );
        }
        tally
    }

    /// All of one sequence: every frame, then its lines.
    fn record(&self, id: &[u8], codes: &[u8], segs: &mut Vec<Seg>, t: &mut Vec<u8>) -> Tally {
        segs.clear();
        let mut total = 0;
        for k in 0..self.frames() {
            total += self.frame(codes, k, segs);
        }
        self.write(id, codes.len(), segs, total, t)
    }
}

/// A GFF3 seqid: bytes outside `[a-zA-Z0-9.:^*$@!+_?|-]` as %XX.
fn gff_escape(id: &[u8], out: &mut Vec<u8>) {
    for &b in id {
        if b.is_ascii_alphanumeric() || b".:^*$@!+_?|-".contains(&b) {
            out.push(b);
        } else {
            let _ = write!(out, "%{b:02X}");
        }
    }
}

/// Keeps the best of overlapping segments (--best): from the highest score
/// down (ties by position), a segment is dropped if a kept one overlaps at
/// least half of the shorter of the two, on either strand and in any frame.
/// Kept segments can still overlap a little, as exons' segments often do at
/// their ends. The order of `segs` is kept.
fn best_only(segs: &mut Vec<Seg>) {
    let mut order: Vec<usize> = (0..segs.len()).collect();
    let at = |s: &Seg| (s.start, s.end, s.reverse);
    order.sort_unstable_by(|&i, &j| {
        (segs[j].score.key().cmp(&segs[i].score.key())).then(at(&segs[i]).cmp(&at(&segs[j])))
    });
    // kept segments by (start, index), to their end; a kept segment that
    // overlaps [s, e] starts in [s - longest kept + 1, e]
    let mut kept: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    let mut longest = 0;
    let mut keep = vec![false; segs.len()];
    for i in order {
        let (s, e) = (segs[i].start, segs[i].end);
        let len = e - s + 1;
        let from = (s + 1).saturating_sub(longest);
        let clash = kept
            .range((from, 0)..=(e, usize::MAX))
            .any(|(&(ks, _), &ke)| {
                let shared = (e.min(ke) + 1).saturating_sub(s.max(ks));
                2 * shared >= len.min(ke - ks + 1) && shared > 0
            });
        if !clash {
            kept.insert((s, i), e);
            longest = longest.max(len);
            keep[i] = true;
        }
    }
    let mut k = 0;
    segs.retain(|_| {
        k += 1;
        keep[k - 1]
    });
}

/// Totals for the run's summary line.
#[derive(Default)]
struct Tally {
    seqs: u64,
    bases: u64,
    segs: u64,
    /// bases covered, or (--classic) hexamer's sum of segment lengths
    covered: u64,
}

impl Tally {
    fn add(&mut self, o: &Tally) {
        self.seqs += o.seqs;
        self.bases += o.bases;
        self.segs += o.segs;
        self.covered += o.covered;
    }
}

/// A sequence to scan: ID and base codes.
struct Seq {
    id: Vec<u8>,
    codes: Vec<u8>,
}

/// Work for one thread: a batch of short sequences, or one frame of a long
/// one (so that a genome of a few long chromosomes still uses every
/// thread).
enum Job {
    Batch(Vec<Seq>),
    Frame(Arc<Seq>, usize),
}

enum Done {
    Text(Vec<u8>, Tally),
    Part(Arc<Seq>, usize, Vec<Seg>, u64),
}

pub fn hexamer(ctx: &Ctx, a: &HexamerArgs) -> Result<()> {
    if !a.threshold.is_finite() {
        bail!("-T must be a number of bits");
    }
    let tab = read_table(&a.table)?;
    let feature = match &a.feature {
        Some(f) => f.clone(),
        // hexamer used the argument as given
        None if a.classic => a.table.display().to_string(),
        None => a
            .table
            .file_name()
            .map(|f| f.to_string_lossy().into_owned())
            .unwrap_or_else(|| a.table.display().to_string()),
    };
    if feature.contains(['\t', '\n']) {
        bail!("-F can't contain a tab or line break");
    }
    let sc = Scan {
        tab,
        step: if a.noncoding { 1 } else { 3 },
        thresh: a.threshold,
        thresh_micro: (a.threshold * MICRO).round() as i64,
        classic: a.classic,
        summary: a.summary,
        best: a.best,
        feature,
    };
    let mut out = ctx.out()?;
    if !a.classic {
        if a.summary {
            out.put(b"id\tlength\tsegments\tcovered\tcovered_pct\n")?;
        } else {
            out.put(b"##gff-version 3\n")?;
        }
    }
    // short sequences go to the workers in batches of about this many
    // bases; longer ones are split by frame
    const BATCH: usize = 1 << 20;
    let mut tally = Tally::default();
    ctx.each_input(&a.input.files, |_, _, r| {
        let mut queue: VecDeque<Job> = VecDeque::new();
        let (mut pending, mut pending_total) = (Vec::new(), 0u64);
        crate::par::ordered(
            ctx.threads,
            || -> Result<Option<Job>> {
                let mut batch = Vec::new();
                let mut size = 0;
                while queue.is_empty() && size < BATCH {
                    let Some(rec) = r.next()? else { break };
                    let mut codes = Vec::with_capacity(rec.raw.len());
                    codes_of(rec.raw, &mut codes);
                    if sc.classic {
                        // hexamer reads N (and, here, any other code) as C
                        for c in codes.iter_mut() {
                            if *c == BAD {
                                *c = 1;
                            }
                        }
                    }
                    let s = Seq {
                        id: id_of(rec.head).to_vec(),
                        codes,
                    };
                    if s.codes.len() >= BATCH && ctx.threads > 1 {
                        if !batch.is_empty() {
                            queue.push_back(Job::Batch(std::mem::take(&mut batch)));
                        }
                        let s = Arc::new(s);
                        for k in 0..sc.frames() {
                            queue.push_back(Job::Frame(Arc::clone(&s), k));
                        }
                    } else {
                        size += s.codes.len() + 1;
                        batch.push(s);
                    }
                }
                if !batch.is_empty() {
                    queue.push_back(Job::Batch(batch));
                }
                Ok(queue.pop_front())
            },
            Vec::new,
            |segs: &mut Vec<Seg>, job: Job| match job {
                Job::Batch(seqs) => {
                    let mut t = Vec::new();
                    let mut tally = Tally::default();
                    for s in &seqs {
                        tally.add(&sc.record(&s.id, &s.codes, segs, &mut t));
                    }
                    Done::Text(t, tally)
                }
                Job::Frame(s, k) => {
                    let mut part = Vec::new();
                    let total = sc.frame(&s.codes, k, &mut part);
                    Done::Part(s, k, part, total)
                }
            },
            |d: Done| {
                match d {
                    Done::Text(t, n) => {
                        tally.add(&n);
                        out.put(&t)?;
                    }
                    // a long sequence's frames come in order, one after another
                    Done::Part(s, k, part, total) => {
                        pending.extend(part);
                        pending_total += total;
                        if k + 1 == sc.frames() {
                            let mut t = Vec::new();
                            tally.add(&sc.write(
                                &s.id,
                                s.codes.len(),
                                &mut pending,
                                pending_total,
                                &mut t,
                            ));
                            pending.clear();
                            pending_total = 0;
                            out.put(&t)?;
                        }
                    }
                }
                Ok(())
            },
        )
    })?;
    out.finish()?;
    let pct = if tally.bases > 0 {
        100.0 * tally.covered as f64 / tally.bases as f64
    } else {
        0.0
    };
    let fmt = mmio::log::fmt::count;
    if a.classic {
        mmio::log::step!(
            "{} sequences, {} bases: {} segments over {} bits, {} bases long in all (hexamer's sum over frames)",
            fmt(tally.seqs),
            fmt(tally.bases),
            fmt(tally.segs),
            a.threshold,
            fmt(tally.covered)
        );
    } else {
        mmio::log::step!(
            "{} sequences, {} bases: {} segments over {} bits, covering {} bases ({pct:.2}%)",
            fmt(tally.seqs),
            fmt(tally.bases),
            fmt(tally.segs),
            a.threshold,
            fmt(tally.covered)
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::util::Rng;

    /// Maximal segments by their definition (Ruzzo and Tompa): positive
    /// segments all of whose proper subsegments score less, and that no
    /// larger such segment contains. Slow; for short inputs.
    fn brute_maximal(x: &[f64]) -> Vec<(usize, usize)> {
        let sum = |a: usize, b: usize| x[a..=b].iter().sum::<f64>();
        let n = x.len();
        let mut good = Vec::new();
        for a in 0..n {
            for b in a..n {
                let s = sum(a, b);
                let ok = s > 0.0
                    && (a..=b).all(|a2| (a2..=b).all(|b2| (a2, b2) == (a, b) || sum(a2, b2) < s));
                if ok {
                    good.push((a, b));
                }
            }
        }
        good.iter()
            .copied()
            .filter(|&(a, b)| {
                !good
                    .iter()
                    .any(|&(a2, b2)| (a2, b2) != (a, b) && a2 <= a && b <= b2)
            })
            .collect()
    }

    /// Exact's segments of small whole numbers (`None`: a barrier).
    fn exact(x: &[Option<f64>]) -> Vec<(usize, usize, f64)> {
        let mut e = Exact::new(i64::MIN);
        for (m, v) in x.iter().enumerate() {
            match v {
                Some(v) => e.push(m, *v as i64),
                None => e.flush(),
            }
        }
        e.flush();
        e.out
            .into_iter()
            .map(|(a, b, s)| (a, b, s as f64))
            .collect()
    }

    #[test]
    fn exact_segments_are_the_maximal_ones() {
        let mut rng = Rng::new(3);
        for _ in 0..3000 {
            let n = 1 + rng.below(12) as usize;
            // small integers: many ties and zeros
            let x: Vec<f64> = (0..n).map(|_| rng.below(9) as f64 - 5.0).collect();
            let got: Vec<(usize, usize)> = exact(&x.iter().map(|&v| Some(v)).collect::<Vec<_>>())
                .into_iter()
                .map(|(a, b, s)| {
                    assert_eq!(s, x[a..=b].iter().sum::<f64>());
                    (a, b)
                })
                .collect();
            assert_eq!(got, brute_maximal(&x), "{x:?}");
        }
    }

    #[test]
    fn barriers_split_segments() {
        let mut rng = Rng::new(5);
        for _ in 0..2000 {
            let n = 1 + rng.below(16) as usize;
            let x: Vec<Option<f64>> = (0..n)
                .map(|_| (rng.below(6) != 0).then(|| rng.below(9) as f64 - 4.0))
                .collect();
            // each run between barriers on its own
            let mut want = Vec::new();
            let mut from = 0;
            for end in (0..=n).filter(|&i| i == n || x[i].is_none()) {
                let part: Vec<f64> = x[from..end].iter().map(|v| v.unwrap()).collect();
                want.extend(
                    brute_maximal(&part)
                        .into_iter()
                        .map(|(a, b)| (a + from, b + from)),
                );
                from = end + 1;
            }
            let got: Vec<(usize, usize)> = exact(&x).into_iter().map(|(a, b, _)| (a, b)).collect();
            assert_eq!(got, want, "{x:?}");
        }
    }

    /// hexamer.c's processPartial, arrays and all, on one frame's sums.
    fn c_process_partial(p: &[f32], thresh: f32) -> Vec<(usize, usize, f32)> {
        let n = p.len();
        let (mut mins, mut maxes) = (vec![0; n], vec![0; n]);
        let mut k = 0;
        for i in 0..n {
            if p[i] < p[k] {
                k = i;
            }
            mins[i] = k;
        }
        k = n - 1;
        for i in (0..n).rev() {
            if p[i] > p[k] {
                k = i;
            }
            maxes[i] = k;
        }
        (0..n)
            .filter(|&i| mins[maxes[i]] == i && p[maxes[i]] - p[i] > thresh)
            .map(|i| (i, maxes[i], p[maxes[i]] - p[i]))
            .collect()
    }

    #[test]
    fn classic_segments_are_process_partials() {
        let mut rng = Rng::new(9);
        for _ in 0..5000 {
            let n = 1 + rng.below(40) as usize;
            let v: Vec<f32> = (0..n).map(|_| rng.below(7) as f32 - 3.5).collect();
            let thresh = [0.0f32, -1.0, 2.0][rng.below(3) as usize];
            let mut c = Classic::new();
            let mut p = Vec::new();
            let mut s = 0f32;
            for &x in &v {
                c.push(x);
                s += x;
                p.push(s);
            }
            assert_eq!(c.segments(thresh), c_process_partial(&p, thresh), "{v:?}");
        }
    }

    fn codes(s: &str) -> Vec<u8> {
        let mut c = Vec::new();
        codes_of(s.as_bytes(), &mut c);
        c
    }

    fn index(s: &[u8]) -> usize {
        s.iter()
            .fold(0, |i, &b| (i << 2) | CODE[b as usize] as usize)
    }

    #[test]
    fn frames_read_both_strands() {
        // odd length: the middle base is complemented on the reverse strand
        let s = "ACGTTGCAAGT";
        let rc = String::from_utf8(seq::revcomp_of(s.as_bytes())).unwrap();
        for (rev, strand) in [(false, s), (true, rc.as_str())] {
            for (step, off) in [(3, 0), (3, 1), (3, 2), (1, 0)] {
                let mut got = Vec::new();
                let c = codes(s);
                let f = |m: usize, i: usize, clean: bool| got.push((m, i, clean));
                if rev {
                    scan_frame::<true>(&c, step, off, f);
                } else {
                    scan_frame::<false>(&c, step, off, f);
                }
                let b = strand.as_bytes();
                let want: Vec<(usize, usize, bool)> = (off..)
                    .step_by(step)
                    .take_while(|p| p + 6 <= b.len())
                    .enumerate()
                    .map(|(m, p)| (m, index(&b[p..p + 6]), true))
                    .collect();
                assert_eq!(got, want, "rev {rev} step {step} off {off}");
            }
        }
    }

    #[test]
    fn non_acgt_marks_hexamers() {
        let c = codes("ACGTNACGTACGTA");
        let mut clean = Vec::new();
        scan_frame::<false>(&c, 1, 0, |_, _, ok| clean.push(ok));
        // hexamers starting at 0..=4 hold the N at 4
        assert_eq!(
            clean,
            [false, false, false, false, false, true, true, true, true]
        );
    }

    #[test]
    fn training_hexamers_leave_out_the_last_codon() {
        let mut got = Vec::new();
        each_training_hexamer(&codes("ATGAAACCCTAA"), false, |h| got.push(h));
        assert_eq!(
            got,
            [Some(index(b"ATGAAA")), Some(index(b"AAACCC"))],
            "codon pairs 1-2, 2-3; not 3-4 (the stop)"
        );
        got.clear();
        // as hextable's `i < len-3`, a trailing partial codon is no codon
        each_training_hexamer(&codes("ATGAAACCCTA"), false, |h| got.push(h));
        assert_eq!(got.len(), 2);
        got.clear();
        each_training_hexamer(&codes("ATGAAACCN"), false, |h| got.push(h));
        assert_eq!(got, [Some(index(b"ATGAAA"))]);
        got.clear();
        each_training_hexamer(&codes("ATGNAACCCTTT"), false, |h| got.push(h));
        assert_eq!(got, [None, None]);
        got.clear();
        each_training_hexamer(&codes("ATGAAAC"), true, |h| got.push(h));
        assert_eq!(got, [Some(index(b"ATGAAA")), Some(index(b"TGAAAC"))]);
    }

    #[test]
    fn standard_stops_are_hextables() {
        let s = stop_codons(1).unwrap();
        let idx: Vec<usize> = (0..64).filter(|&i| s[i]).collect();
        // TAA, TAG, TGA: hextable's 48, 50, 56
        assert_eq!(idx, [48, 50, 56]);
        let mt = stop_codons(2).unwrap();
        let idx: Vec<usize> = (0..64).filter(|&i| mt[i]).collect();
        // AGA, AGG, TAA, TAG
        assert_eq!(idx, [8, 10, 48, 50]);
        assert!(stop_codons(7).is_err());
    }

    #[test]
    fn composition_keys_are_compositions() {
        let mut seen = std::collections::HashMap::new();
        for i in 0..NHEX {
            let mut comp = [0; 4];
            let mut j = i;
            for _ in 0..6 {
                comp[j & 3] += 1;
                j >>= 2;
            }
            let k = comp_key(i);
            assert_eq!(*seen.entry(k).or_insert(comp), comp);
        }
        assert_eq!(seen.len(), 84);
    }

    #[test]
    fn tables_round_trip() {
        let t: Vec<f32> = (0..NHEX)
            .map(|i| {
                if i % 11 == 0 {
                    STOP
                } else {
                    (i as f32 - 2000.0) / 700.0
                }
            })
            .collect();
        let text = format_table(&t);
        let back = parse_table(std::str::from_utf8(&text).unwrap(), "t").unwrap();
        let err = parse_table("1 2 3", "t").err().unwrap().to_string();
        assert!(err.contains("t has 3 numbers"), "{err}");
        let err = parse_table("1 x 3", "t").err().unwrap().to_string();
        assert!(err.contains("entry 2 is 'x'"), "{err}");
        for (a, b) in t.iter().zip(&back.f32) {
            assert!((a - b).abs() < 0.0006, "{a} {b}");
        }
        assert_eq!(&text[..16], b"  -100.0  -2.856");
    }

    #[test]
    fn coverage_counts_each_base_once() {
        let sc = Scan {
            tab: Table {
                f32: vec![0.0; NHEX],
                micro: vec![0; NHEX],
            },
            step: 3,
            thresh: 0.0,
            thresh_micro: 0,
            classic: false,
            summary: true,
            best: false,
            feature: "x".into(),
        };
        let seg = |start, end, reverse| Seg {
            start,
            end,
            score: Score::Micro(1),
            reverse,
        };
        let mut segs = vec![
            seg(10, 30, true),
            seg(1, 12, false),
            seg(40, 45, false),
            seg(20, 25, false),
        ];
        let mut t = Vec::new();
        let n = sc.write(b"s", 100, &mut segs, 0, &mut t);
        assert_eq!(n.covered, 30 + 6);
        assert_eq!(t, b"s\t100\t4\t36\t36.00\n");
    }

    /// --best against a plain quadratic version, on random segments with
    /// many ties and nested, abutting and one-base overlaps.
    #[test]
    fn best_keeps_the_best_of_overlapping() {
        let half = |a: &Seg, b: &Seg| {
            let shared = (a.end.min(b.end) + 1).saturating_sub(a.start.max(b.start));
            let short = (a.end - a.start).min(b.end - b.start) + 1;
            shared > 0 && 2 * shared >= short
        };
        let mut rng = Rng::new(11);
        for _ in 0..3000 {
            let n = rng.below(25) as usize;
            let mut segs: Vec<Seg> = (0..n)
                .map(|_| {
                    let start = 1 + rng.below(60) as usize;
                    Seg {
                        start,
                        end: start + rng.below(30) as usize,
                        score: Score::Micro(rng.below(8) as i64),
                        reverse: rng.below(2) == 1,
                    }
                })
                .collect();
            let mut order: Vec<&Seg> = segs.iter().collect();
            order.sort_by_key(|s| (-s.score.key(), s.start, s.end, s.reverse));
            let mut want: Vec<&Seg> = Vec::new();
            for s in order {
                if !want.iter().any(|k| half(s, k)) {
                    want.push(s);
                }
            }
            let key = |s: &Seg| (s.start, s.end, s.reverse, s.score.key());
            let mut want: Vec<_> = want.into_iter().map(key).collect();
            want.sort();
            let before: Vec<_> = segs.iter().map(key).collect();
            best_only(&mut segs);
            let got: Vec<_> = segs.iter().map(key).collect();
            // the order is kept
            let mut it = before.iter();
            assert!(got.iter().all(|g| it.any(|b| b == g)));
            let mut got = got;
            got.sort();
            assert_eq!(got, want);
        }
    }
}
