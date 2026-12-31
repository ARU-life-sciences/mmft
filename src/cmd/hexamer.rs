//! `mmft hextable` and `mmft hexamer`: likely coding segments from
//! composition-normalised hexamer tables. A port of Richard Durbin's hexamer
//! (<https://github.com/richarddurbin/hexamer>, MIT; see LICENSE-hexamer),
//! with its bugs fixed. The tables and the segments are the library's
//! [`crate::hexamer`]; this is the command line, its report, its output and
//! its threads.

use super::{Ctx, Files};
use crate::hexamer::{
    best_only, codes_of, composition_table, each_training_hexamer, format_table, ratio_table,
    sort_segs, stop_codons, Counts, Options, Scanner, Seg, Table, BAD,
};
use crate::io::fasta::id_of;
use anyhow::{bail, Context, Result};
use clap::Args;
use std::collections::VecDeque;
use std::io::Write;
use std::path::PathBuf;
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

// ----------------------------------------------------------- hextable

pub fn hextable(ctx: &Ctx, a: &HextableArgs) -> Result<()> {
    let stops = stop_codons(a.code)?;
    let stops = (!a.noncoding).then_some(&stops);
    let mut train = if a.noncoding {
        Counts::every_position()
    } else {
        Counts::in_frame()
    };
    let mut kept: Vec<Vec<u8>> = Vec::new();
    let mut buf = Vec::new();
    ctx.each_input(&a.files, |_, _, r| {
        while let Some(rec) = r.next()? {
            codes_of(rec.raw, &mut buf);
            train.add_codes(&buf);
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
            let mut b = if a.noncoding {
                Counts::every_position()
            } else {
                Counts::in_frame()
            };
            let mut r = ctx.reader(Some(bg))?;
            while let Some(rec) = r
                .next()
                .with_context(|| format!("reading {}", bg.display()))?
            {
                codes_of(rec.raw, &mut buf);
                b.add_codes(&buf);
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

/// What to find (the library's [`Scanner`]) and how to report it.
struct Scan {
    sc: Scanner,
    summary: bool,
    feature: String,
}

impl Scan {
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
        if self.sc.best {
            best_only(segs);
        }
        let mut tally = Tally {
            seqs: 1,
            bases: len as u64,
            segs: segs.len() as u64,
            covered: total,
        };
        if self.sc.classic {
            if self.summary {
                t.extend_from_slice(id);
                let _ = writeln!(t, "\t{len}\t{total}");
                return tally;
            }
            let frame = if self.sc.step == 3 { '0' } else { '.' };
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
        sort_segs(segs);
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
        let phase = if self.sc.step == 3 { '0' } else { '.' };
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
        for k in 0..self.sc.frames() {
            total += self.sc.frame(codes, k, segs);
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
    let tab = Table::read(&a.table)?;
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
    let mut sc = Scanner::new(
        tab,
        Options {
            threshold: a.threshold,
            every_position: a.noncoding,
            best: a.best,
        },
    )?;
    sc.classic = a.classic;
    let sc = Scan {
        sc,
        summary: a.summary,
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
    let frames = sc.sc.frames();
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
                    if a.classic {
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
                        for k in 0..frames {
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
                    let total = sc.sc.frame(&s.codes, k, &mut part);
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
                        if k + 1 == frames {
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
    use crate::hexamer::Score;

    #[test]
    fn coverage_counts_each_base_once() {
        let mut sc = Scanner::new(
            Table::parse(&"0 ".repeat(4096)).unwrap(),
            Options {
                threshold: 0.0,
                ..Options::default()
            },
        )
        .unwrap();
        sc.classic = false;
        let sc = Scan {
            sc,
            summary: true,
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
}
