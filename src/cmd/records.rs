//! Record selection and per-record transforms: grep, filter, regex, seq,
//! reverse, translate, head, rename, min.

use super::pieces::{self, Plan, Pool};
use super::reads::{self, Mate};
use super::{write_record, Ctx, Files, Width, Wrap};
use crate::io::fasta::{desc_of, id_of, Format, Record};
use crate::io::output::{Out, Wrapping};
use crate::io::scan::{self, FqRec};
use crate::qual;
use crate::seq;
use crate::translate::{Code, TABLES};
use anyhow::{bail, Context, Result};
use clap::{ArgGroup, Args};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

#[derive(Args, Debug)]
pub struct WrapFiles {
    #[command(flatten)]
    pub input: Files,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
#[command(
    after_help = "Every sequence is rewritten at the same width, whatever its lines were. \
FASTQ is always one line, so it passes through unchanged.

Examples:
  mmft wrap asm.fa > wrapped.fa          60 bases per line
  mmft wrap -w 80 -o asm.fa.gz asm.fa    80 per line, written as BGZF
  mmft flatten asm.fa.gz | grep -c GAATTC"
)]
pub struct WrapArgs {
    #[command(flatten)]
    pub input: Files,
    /// Bases per line (0 = one line, as `flatten`)
    #[arg(short = 'w', long, value_name = "N", default_value_t = 60)]
    pub width: usize,
}

#[derive(Args, Debug)]
#[command(
    after_help = "FASTQ is already one line, so it passes through unchanged.

Examples:
  mmft flatten asm.fa > one_line.fa
  mmft flatten asm.fa.gz | paste - - | head    ID and sequence side by side"
)]
pub struct FlattenArgs {
    #[command(flatten)]
    pub input: Files,
}

#[derive(Args, Debug)]
#[command(
    after_help = "IDs are the header up to the first space/tab. With -p/-f, reading a \
file stops once every ID has been found (IDs are assumed unique). With --pairs (interleaved \
mates), a pair is kept if either mate matches, and an ID may be given without its /1 or /2.

Examples:
  mmft grep -p chr1,chr2 genome.fa
  mmft grep -f ids.txt -v reads.fq.gz          drop listed reads
  mmft grep --pairs -f ids.txt pairs.fq.gz      listed pairs, both mates"
)]
pub struct GrepArgs {
    #[command(flatten)]
    pub input: Files,
    /// ID(s) to keep; repeat or comma-separate (-p chr1,chr2)
    #[arg(
        short = 'p',
        long = "pattern",
        value_name = "ID",
        value_delimiter = ','
    )]
    pub ids: Vec<String>,
    /// File of IDs, one per line (first word; a leading '>' is ignored, so a
    /// .fai or `mmft len` output works)
    #[arg(short = 'f', long = "file", value_name = "FILE")]
    pub id_file: Option<PathBuf>,
    /// Regex matched against the header (ID + description)
    #[arg(short = 'r', long, value_name = "REGEX")]
    pub regex: Option<String>,
    /// Match the regex against the ID only
    #[arg(long)]
    pub id_only: bool,
    /// Keep records that do NOT match
    #[arg(short = 'v', long)]
    pub invert: bool,
    /// Print the number of matching records per file instead of records
    #[arg(short = 'c', long)]
    pub count: bool,
    /// Interleaved pairs: keep a pair if either mate matches (with -v, if
    /// neither does); -c counts pairs
    #[arg(long)]
    pub pairs: bool,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
pub struct FilterArgs {
    #[command(flatten)]
    pub input: Files,
    /// File of IDs, one per line
    #[arg(short = 'f', long = "file", value_name = "FILE", required = true)]
    pub id_file: PathBuf,
    /// Keep records that are NOT listed
    #[arg(short = 'v', long)]
    pub invert: bool,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
pub struct RegexArgs {
    #[command(flatten)]
    pub input: Files,
    /// Regex matched against the header (ID + description)
    #[arg(short = 'r', long, value_name = "REGEX", required = true)]
    pub regex: String,
    /// Keep records that do NOT match
    #[arg(short = 'i', long = "inverse", visible_short_alias = 'v')]
    pub invert: bool,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
#[command(
    after_help = "Filters (-m, -M, -Q) apply to each record as read (-m and -M after gap \
removal). -Q keeps reads whose mean quality, the Phred score of their mean error probability \
(Phred+33), is at least Q; a read of 150 bases all at Q37 passes -Q 37 (seqkit's rounding \
drops it). With --pairs, the input is interleaved mates (R1, R2, R1, ...): a pair is kept \
only if both mates pass, as fastp does, and the mates' IDs are checked.

Examples:
  mmft seq -m 1000 -i -w 0 asm.fa               >= 1 kb, bare IDs, one line each
  mmft seq -Q 20 -m 50 reads.fq.gz              reads of mean Q >= 20 and >= 50 bases
  mmft seq --pairs -Q 25 pairs.fq.gz            pairs whose mates both have mean Q >= 25
  mmft seq -a reads.fq > reads.fa               FASTQ to FASTA"
)]
pub struct SeqArgs {
    #[command(flatten)]
    pub input: Files,
    /// Keep sequences at least this long
    #[arg(short = 'm', long, value_name = "N")]
    pub min_len: Option<u64>,
    /// Keep sequences at most this long
    #[arg(short = 'M', long, value_name = "N")]
    pub max_len: Option<u64>,
    /// Uppercase sequences
    #[arg(short = 'u', long, conflicts_with = "lower")]
    pub upper: bool,
    /// Lowercase sequences
    #[arg(short = 'l', long)]
    pub lower: bool,
    /// Reverse-complement sequences
    #[arg(short = 'r', long)]
    pub revcomp: bool,
    /// Drop descriptions: keep only the ID in headers
    #[arg(short = 'i', long)]
    pub id_only: bool,
    /// Remove alignment gaps ('-' and '.')
    #[arg(short = 'g', long)]
    pub remove_gaps: bool,
    /// Write FASTA even for FASTQ input (drop the qualities)
    #[arg(short = 'a', long)]
    pub fasta: bool,
    /// Keep reads whose mean quality is at least Q (FASTQ): the Phred score
    /// of their mean error probability, as seqkit seq -Q
    #[arg(short = 'Q', long, value_name = "Q")]
    pub min_qual: Option<f64>,
    /// Interleaved pairs: keep a pair only if both mates pass the filters
    #[arg(long)]
    pub pairs: bool,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
#[command(
    after_help = "Frames: 1,2,3 forward; -1,-2,-3 on the reverse complement \
(-1 starts at the last base); 6 = all six. With several frames, '_frame=F' is appended to each ID."
)]
pub struct TranslateArgs {
    #[command(flatten)]
    pub input: Files,
    /// Frame(s) to translate: e.g. 1 | 1,2,3 | -1 | 6 (all six) [default: 1]
    #[arg(short = 'f', long, value_name = "LIST", allow_hyphen_values = true)]
    pub frames: Option<String>,
    /// NCBI genetic code (1 standard, 2 vertebrate mito, 5 invertebrate mito, 11 bacterial...)
    #[arg(short = 'T', long, value_name = "ID", default_value_t = 1)]
    pub table: u8,
    /// Remove a trailing stop codon ('*') from each translation
    #[arg(short = 'x', long)]
    pub trim_stop: bool,
    /// List the genetic codes and exit
    #[arg(long)]
    pub list_tables: bool,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
pub struct HeadArgs {
    #[command(flatten)]
    pub input: Files,
    /// Number of records
    #[arg(short = 'n', long, value_name = "N", default_value_t = 10)]
    pub number: u64,
    /// Interleaved pairs: -n counts pairs
    #[arg(long)]
    pub pairs: bool,
    #[command(flatten)]
    pub wrap: Wrap,
}

#[derive(Args, Debug)]
#[command(
    after_help = "With -e, every match of the regex in a header (ID and description) is \
replaced first; -m, -N, -p and -i then apply to the result.

Examples:
  mmft rename -m old2new.tsv asm.fa           IDs from a two-column map
  mmft rename -N -p ctg_ -i asm.fa            ctg_1, ctg_2, ... without descriptions
  mmft rename -p hap1_ asm.fa                 prefix every ID
  mmft rename -e '.*' -r mito mito.fa         the whole header becomes 'mito'
  mmft rename -e '\\|.*' -r '' x.fa           drop everything from the first '|'
  mmft rename -e '^' -r 'r{nr}_' reads.fq     r1_, r2_, ... before each header"
)]
pub struct RenameArgs {
    #[command(flatten)]
    pub input: Files,
    /// Two-column (whitespace-separated) map: old ID, new ID. Unlisted IDs are kept
    #[arg(short = 'm', long, value_name = "FILE")]
    pub map: Option<PathBuf>,
    /// Prefix added to every (new) ID
    #[arg(short = 'p', long, value_name = "STR")]
    pub prefix: Option<String>,
    /// Replace IDs with a running number (1, 2, ...), after any --prefix
    #[arg(short = 'N', long)]
    pub number: bool,
    /// Drop descriptions
    #[arg(short = 'i', long)]
    pub id_only: bool,
    /// Error if an ID is missing from the map
    #[arg(long, requires = "map")]
    pub strict: bool,
    /// Regex to replace in every header (all matches), with -r
    #[arg(short = 'e', long, value_name = "REGEX", requires = "replace")]
    pub regex: Option<String>,
    /// Replacement for -e: $1 or ${name} for groups, {nr} for the record number
    #[arg(short = 'r', long, value_name = "STR", requires = "regex")]
    pub replace: Option<String>,
}

#[derive(Args, Debug)]
#[command(group(ArgGroup::new("to").required(true).args(["position", "motif", "file"])))]
#[command(
    after_help = "Rotates circular sequences (organelles, plasmids) to a new first base. \
With -m, the first match of the motif (IUPAC, either case, also across the origin) becomes \
the start; with -b a match on the reverse strand counts too, and the sequence is then \
reverse-complemented so the motif reads forward from base 1. Sequences without a match, or \
missing from -f, are written unchanged. -t prints what was done, as -f reads it back: ID, \
new first base (1-based, old coordinates), strand, length.

Examples:
  mmft rotate -p 1001 plasmid.fa              base 1001 becomes base 1
  mmft rotate -m ATGACCATG -b mito.fa         start at a gene's first bases, either strand
  mmft rotate -f starts.tsv -t asm.fa 2> moved.tsv   per-sequence starts (ID POS [+|-])"
)]
pub struct RotateArgs {
    #[command(flatten)]
    pub input: Files,
    /// New first base (1-based) of every sequence
    #[arg(short = 'p', long, value_name = "POS")]
    pub position: Option<String>,
    /// Start each sequence at the first match of this motif
    #[arg(short = 'm', long, value_name = "SEQ")]
    pub motif: Option<String>,
    /// With -m, also match the reverse strand (then reverse-complement the sequence)
    #[arg(short = 'b', long, requires = "motif")]
    pub both_strands: bool,
    /// Per-sequence starts: ID, POS (1-based) and optionally a strand; '-' gives the
    /// reverse complement, starting at the complement of POS
    #[arg(short = 'f', long, value_name = "FILE")]
    pub file: Option<PathBuf>,
    /// Print ID, new first base, strand and length of each sequence to stderr
    /// (with --quiet, without the start line and summary there)
    #[arg(short = 't', long)]
    pub track: bool,
    #[command(flatten)]
    pub wrap: Wrap,
}

/// Writes `rec` unchanged (raw lines, or FASTQ), or rewrapped if a width was given.
fn write_rec(out: &mut Out, rec: &Record, w: &mut Width, buf: &mut Vec<u8>) -> std::io::Result<()> {
    write_record(out, rec.head, rec.raw, rec.qual, w, buf)
}

fn read_ids(path: &Path) -> Result<HashSet<Vec<u8>>> {
    let f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let mut ids = HashSet::new();
    for line in BufReader::new(f).split(b'\n') {
        let line = line?;
        let line = line.strip_prefix(b">").unwrap_or(&line);
        if let Some(tok) = line
            .split(|b| b.is_ascii_whitespace())
            .find(|t| !t.is_empty())
        {
            ids.insert(tok.to_vec());
        }
    }
    Ok(ids)
}

struct Select {
    ids: HashSet<Vec<u8>>,
    re: Option<regex::bytes::Regex>,
    id_only: bool,
    invert: bool,
}

impl Select {
    #[inline]
    fn hit(&self, head: &[u8]) -> bool {
        let id = id_of(head);
        let m = self.ids.contains(id)
            || self
                .re
                .as_ref()
                .is_some_and(|r| r.is_match(if self.id_only { id } else { head }));
        m != self.invert
    }

    /// `hit` for a mate: its ID may also be listed without its /1 or /2.
    fn hit_mate(&self, head: &[u8]) -> bool {
        let key = reads::mate_key(head);
        if key.len() < id_of(head).len() && self.ids.contains(key) {
            return !self.invert;
        }
        self.hit(head)
    }

    /// Can stop reading once every listed ID was seen.
    fn can_stop_early(&self) -> bool {
        !self.invert && self.re.is_none() && !self.ids.is_empty()
    }
}

/// A chunk's `grep` output: its text, hits, and each listed ID found (with
/// the text length and hits up to it).
type Hits = (Vec<u8>, u64, Vec<(Vec<u8>, usize, u64)>);

fn run_select(
    ctx: &Ctx,
    files: &[PathBuf],
    sel: &Select,
    wrap: &Wrap,
    count: bool,
    pairs: bool,
) -> Result<()> {
    let mut out = ctx.out()?;
    let mut buf = Vec::new();
    let mut w = Width::new(wrap, 80);
    let show = files.len() > 1;
    ctx.each_input(files, |lab, _, r| {
        let mut n = 0u64;
        if pairs {
            // a pair goes if either mate matches; with -v, each mate's
            // "hit" is a non-match, so both must be
            reads::pairs(
                ctx,
                r,
                &mut w,
                || (),
                |_, t, m| {
                    if !count {
                        m.write_into(t);
                    }
                    sel.hit_mate(m.head)
                },
                |p| {
                    let [x, y] = p.keep;
                    if (sel.invert && x && y) || (!sel.invert && (x || y)) {
                        n += 1;
                        if !count {
                            out.put(p.text[0])?;
                            out.put(p.text[1])?;
                        }
                    }
                    Ok(true)
                },
            )?;
            if count {
                if show {
                    out.put(lab.as_bytes())?;
                    out.byte(b'\t')?;
                }
                out.num(n)?;
                out.byte(b'\n')?;
            }
            return Ok(());
        }
        let mut found: HashSet<Vec<u8>> = HashSet::new();
        r.skip_counts();
        if r.peek_format()? == Some(Format::Fastq) {
            // reads, in parallel chunks: each gives its output, hits, and
            // (to stop where the sequential reader would) where each listed
            // ID was found
            let texts = Pool::default();
            let early = sel.can_stop_early();
            scan::fastq_records(
                r,
                ctx.threads,
                || (),
                || (texts.get(), 0u64, Vec::new()),
                |_, (t, k, at): &mut Hits, rec: &FqRec| {
                    if !sel.hit(rec.head) {
                        return;
                    }
                    *k += 1;
                    if !count {
                        pieces::fastq_into(t, rec.head, rec.seq, rec.qual);
                    }
                    if early {
                        at.push((id_of(rec.head).to_vec(), t.len(), *k));
                    }
                },
                |(t, k, at)| {
                    let (mut upto, mut hits, mut go) = (t.len(), k, true);
                    for (id, end, k) in at {
                        found.insert(id);
                        if found.len() == sel.ids.len() {
                            (upto, hits, go) = (end, k, false);
                            break;
                        }
                    }
                    n += hits;
                    out.put(&t[..upto])?;
                    texts.put(t);
                    Ok(go)
                },
            )?;
        }
        while let Some(rec) = r.next()? {
            if !sel.hit(rec.head) {
                continue;
            }
            n += 1;
            if !count {
                write_rec(&mut out, &rec, &mut w, &mut buf)?;
            }
            if sel.can_stop_early() {
                found.insert(rec.id().to_vec());
                if found.len() == sel.ids.len() {
                    break;
                }
            }
        }
        if count {
            if show {
                out.put(lab.as_bytes())?;
                out.byte(b'\t')?;
            }
            out.num(n)?;
            out.byte(b'\n')?;
        }
        Ok(())
    })?;
    Ok(out.finish()?)
}

fn compile(re: &str) -> Result<regex::bytes::Regex> {
    regex::bytes::Regex::new(re).with_context(|| format!("bad regex '{re}'"))
}

pub fn grep(ctx: &Ctx, a: &GrepArgs) -> Result<()> {
    let mut ids: HashSet<Vec<u8>> = a
        .ids
        .iter()
        .filter(|s| !s.is_empty())
        .map(|s| s.as_bytes().to_vec())
        .collect();
    if let Some(p) = &a.id_file {
        ids.extend(read_ids(p)?);
    }
    if ids.is_empty() && a.regex.is_none() {
        if a.id_file.is_some() {
            bail!("the ID file is empty");
        }
        bail!("nothing to match: give -p ID, -f FILE and/or -r REGEX");
    }
    let sel = Select {
        ids,
        re: a.regex.as_deref().map(compile).transpose()?,
        id_only: a.id_only,
        invert: a.invert,
    };
    run_select(ctx, &a.input.files, &sel, &a.wrap, a.count, a.pairs)
}

pub fn filter(ctx: &Ctx, a: &FilterArgs) -> Result<()> {
    let sel = Select {
        ids: read_ids(&a.id_file)?,
        re: None,
        id_only: false,
        invert: a.invert,
    };
    run_select(ctx, &a.input.files, &sel, &a.wrap, false, false)
}

pub fn regex(ctx: &Ctx, a: &RegexArgs) -> Result<()> {
    let sel = Select {
        ids: HashSet::new(),
        re: Some(compile(&a.regex)?),
        id_only: false,
        invert: a.invert,
    };
    run_select(ctx, &a.input.files, &sel, &a.wrap, false, false)
}

/// Whether a record of `len` bases (raw sequence `raw`) passes `seq`'s
/// length filters, counted after gap removal if that was asked for.
fn seq_passes(a: &SeqArgs, raw: &[u8], len: usize) -> bool {
    if a.min_len.is_none() && a.max_len.is_none() {
        return true;
    }
    let mut len = len as u64;
    if a.remove_gaps {
        len -= (seq::count_byte(raw, b'-') + seq::count_byte(raw, b'.')) as u64;
    }
    !(a.min_len.is_some_and(|m| len < m) || a.max_len.is_some_and(|m| len > m))
}

/// A read (or a FASTA record on one line) as `seq` writes it, added to
/// `t`; false, writing nothing, if a filter drops it.
fn seq_one(a: &SeqArgs, (s, q): &mut (Vec<u8>, Vec<u8>), t: &mut Vec<u8>, m: &Mate) -> bool {
    if !seq_passes(a, m.seq, m.seq.len()) {
        return false;
    }
    if let (Some(min), Some(x)) = (a.min_qual, m.qual) {
        // a read with no bases has quality 0, as in seqkit; the margin
        // keeps a read whose mean is the cutoff itself
        if qual::mean(x).unwrap_or(0.0) < min - 1e-9 {
            return false;
        }
    }
    s.clear();
    s.extend_from_slice(m.seq);
    q.clear();
    q.extend_from_slice(m.qual.unwrap_or_default());
    let fq = m.qual.is_some();
    if a.remove_gaps {
        let mut k = 0;
        for i in 0..s.len() {
            if s[i] != b'-' && s[i] != b'.' {
                s[k] = s[i];
                if fq {
                    q[k] = q[i];
                }
                k += 1;
            }
        }
        s.truncate(k);
        q.truncate(k.min(q.len()));
    }
    if a.upper {
        s.make_ascii_uppercase();
    } else if a.lower {
        s.make_ascii_lowercase();
    }
    if a.revcomp {
        seq::revcomp(s);
        q.reverse();
    }
    let head = if a.id_only { id_of(m.head) } else { m.head };
    if fq && !a.fasta {
        pieces::fastq_into(t, head, s, q);
    } else {
        let width = if fq {
            a.wrap.width.unwrap_or(0)
        } else {
            m.width
        };
        pieces::fasta_into(t, head, s, width);
    }
    true
}

/// `-Q` needs qualities.
fn need_fastq(r: &mut crate::io::fasta::Reader, what: &str) -> Result<()> {
    match r.peek_format()? {
        Some(Format::Fasta) => bail!("{what} filters by base quality, so it needs FASTQ"),
        _ => Ok(()),
    }
}

pub fn seq(ctx: &Ctx, a: &SeqArgs) -> Result<()> {
    let transform = a.upper || a.lower || a.revcomp || a.remove_gaps;
    let mut out = ctx.out()?;
    let mut w = Width::new(&a.wrap, 80);
    let passes = |raw: &[u8], len: usize| seq_passes(a, raw, len);
    let head_of = |head: &[u8]| if a.id_only { id_of(head) } else { head }.to_vec();
    ctx.each_input(&a.input.files, |_, _, r| {
        if a.min_qual.is_some() {
            need_fastq(r, "-Q")?;
        }
        if a.pairs {
            return reads::pairs(
                ctx,
                r,
                &mut w,
                || (Vec::new(), Vec::new()),
                |b, t, m| seq_one(a, b, t, m),
                |p| {
                    if p.both() {
                        out.put(p.text[0])?;
                        out.put(p.text[1])?;
                    }
                    Ok(true)
                },
            );
        }
        if r.peek_format()? == Some(Format::Fastq) {
            // reads: transformed with their qualities, in parallel chunks
            let texts = Pool::default();
            return scan::fastq_records(
                r,
                ctx.threads,
                || (Vec::new(), Vec::new()),
                || texts.get(),
                |b: &mut (Vec<u8>, Vec<u8>), t: &mut Vec<u8>, rec: &FqRec| {
                    let m = Mate {
                        head: rec.head,
                        seq: rec.seq,
                        qual: Some(rec.qual),
                        width: 0,
                    };
                    seq_one(a, b, t, &m);
                },
                |t| {
                    out.put(&t)?;
                    texts.put(t);
                    Ok(true)
                },
            );
        }
        if !transform && !w.is_fixed() {
            // records copied through as they are
            while let Some(rec) = r.next()? {
                if passes(rec.raw, rec.seq_len()) {
                    out.fasta_raw(&head_of(rec.head), rec.raw)?;
                }
            }
            return Ok(());
        }
        // without gap removal a piece's output position is known up front,
        // so workers can wrap it too
        let plan = Plan {
            reverse: a.revcomp,
            count: !a.remove_gaps,
            ..Plan::default()
        };
        let mut wrap = Wrapping::new(0);
        let pool = Pool::default();
        pieces::run(
            r,
            ctx.threads,
            plan,
            |rec| passes(rec.raw, rec.seq_len()).then(|| (head_of(rec.head), w.for_raw(rec.raw))),
            || (Vec::new(), Vec::new()),
            |(buf, o): &mut (Vec<u8>, Vec<u8>), v| {
                // cache-sized pieces: strip, transform, collect
                o.clear();
                let f = |p: &mut Vec<u8>| -> Result<(), std::convert::Infallible> {
                    if a.remove_gaps {
                        p.retain(|&b| b != b'-' && b != b'.');
                    }
                    if a.upper {
                        p.make_ascii_uppercase();
                    } else if a.lower {
                        p.make_ascii_lowercase();
                    }
                    o.extend_from_slice(p);
                    Ok(())
                };
                let _ = if a.revcomp {
                    seq::revcomp_pieces(v.raw, buf, f)
                } else {
                    seq::clean_pieces(v.raw, buf, f)
                };
                let p = v.piece;
                let m = &p.meta;
                let mut t = pool.get();
                if p.first() && p.last() {
                    // a whole record: format it here too
                    pieces::fasta_into(&mut t, &m.head, o, m.width);
                    (true, t)
                } else if plan.count {
                    let n = o.len() as u64;
                    let at = if a.revcomp {
                        m.len - p.base - n
                    } else {
                        p.base
                    };
                    pieces::wrap_piece(&mut t, o, m.width, at, m.len, p.last());
                    (true, t)
                } else {
                    t.extend_from_slice(o);
                    (false, t)
                }
            },
            |p, (done, o)| {
                if done {
                    if p.first() && !p.last() {
                        out.header_line(&p.meta.head)?;
                    }
                    out.put(&o)?;
                } else {
                    if p.first() {
                        out.header_line(&p.meta.head)?;
                        wrap = Wrapping::new(p.meta.width);
                    }
                    out.put_wrapped(&o, &mut wrap)?;
                    if p.last() {
                        out.end_wrapped(&mut wrap)?;
                    }
                }
                pool.put(o);
                Ok(())
            },
        )
    })?;
    Ok(out.finish()?)
}

/// `seq` with only the given transform and line width.
fn plain_seq(input: &Files, revcomp: bool, wrap: Wrap) -> SeqArgs {
    SeqArgs {
        input: input.clone(),
        min_len: None,
        max_len: None,
        upper: false,
        lower: false,
        revcomp,
        id_only: false,
        remove_gaps: false,
        fasta: false,
        min_qual: None,
        pairs: false,
        wrap,
    }
}

pub fn reverse(ctx: &Ctx, a: &WrapFiles) -> Result<()> {
    seq(ctx, &plain_seq(&a.input, true, a.wrap.clone()))
}

/// Rewrites every sequence at `width` bases per line (0 = one line).
pub fn wrap(ctx: &Ctx, files: &Files, width: usize) -> Result<()> {
    seq(ctx, &plain_seq(files, false, Wrap { width: Some(width) }))
}

fn parse_frames(s: &str) -> Result<Vec<i8>> {
    if s.trim() == "6" {
        return Ok(vec![1, 2, 3, -1, -2, -3]);
    }
    let mut v = Vec::new();
    for t in s.split(',') {
        let f: i8 = t
            .trim()
            .parse()
            .ok()
            .filter(|f: &i8| (1..=3).contains(&f.abs()))
            .with_context(|| format!("bad frame '{t}': use 1,2,3,-1,-2,-3 or 6"))?;
        if !v.contains(&f) {
            v.push(f);
        }
    }
    Ok(v)
}

pub fn translate(ctx: &Ctx, a: &TranslateArgs, default_frames: &str) -> Result<()> {
    if a.list_tables {
        let mut out = ctx.out()?;
        for (id, name, _) in TABLES {
            out.num(*id)?;
            out.byte(b'\t')?;
            out.put(name.as_bytes())?;
            out.byte(b'\n')?;
        }
        return Ok(out.finish()?);
    }
    let code = Code::new(a.table)?;
    let frames = parse_frames(a.frames.as_deref().unwrap_or(default_frames))?;
    let mut out = ctx.out()?;
    let mut w = Width::new(&a.wrap, 80);
    let need_rc = frames.iter().any(|&f| f < 0);
    let need_fwd = frames.iter().any(|&f| f > 0);
    // per record, per frame: forward proteins in order; reverse-frame
    // proteins piece by piece (they are joined from the last piece back)
    let mut prots: Vec<Vec<u8>> = vec![Vec::new(); frames.len()];
    let mut rev_parts: Vec<Vec<Vec<u8>>> = vec![Vec::new(); frames.len()];
    let mut head = Vec::new();
    let plan = Plan {
        before: 2,
        after: 2,
        count: true,
        ..Plan::default()
    };
    ctx.each_input(&a.input.files, |_, _, r| {
        pieces::run(
            r,
            ctx.threads,
            plan,
            |rec| Some((rec.head.to_vec(), w.for_raw(rec.raw))),
            || (Vec::new(), Vec::new()),
            |(fwd, rc): &mut (Vec<u8>, Vec<u8>), v| {
                let p = v.piece;
                let (len, b) = (p.meta.len, p.base);
                fwd.clear();
                seq::strip_non_bases(v.raw, fwd);
                let n = fwd.len() as u64;
                rc.clear();
                if need_rc {
                    seq::strip_non_bases(v.before, rc);
                    rc.extend_from_slice(fwd);
                    seq::revcomp(rc);
                }
                if need_fwd {
                    seq::strip_non_bases(v.after, fwd);
                }
                frames
                    .iter()
                    .map(|&f| {
                        let o = f.unsigned_abs() as u64 - 1;
                        // codons owned by this piece: those whose first base
                        // (in the strand's own order) is in it
                        let (buf, first) = if f > 0 {
                            (&*fwd, b)
                        } else {
                            (&*rc, len - b - n)
                        };
                        let r0 = ((o + 3 - first % 3) % 3) as usize;
                        let mut prot = Vec::new();
                        if (r0 as u64) < n {
                            let owned = (n as usize - r0).div_ceil(3);
                            let cnt = owned.min((buf.len() - r0) / 3);
                            code.translate(&buf[r0..r0 + 3 * cnt], &mut prot);
                        }
                        prot
                    })
                    .collect::<Vec<Vec<u8>>>()
            },
            |p, parts| {
                for (i, part) in parts.into_iter().enumerate() {
                    if frames[i] > 0 {
                        prots[i].extend_from_slice(&part);
                    } else {
                        rev_parts[i].push(part);
                    }
                }
                if !p.last() {
                    return Ok(());
                }
                let full = &p.meta.head;
                for (i, &f) in frames.iter().enumerate() {
                    let mut prot = std::mem::take(&mut prots[i]);
                    if f < 0 {
                        for part in rev_parts[i].drain(..).rev() {
                            prot.extend_from_slice(&part);
                        }
                    }
                    if a.trim_stop && prot.last() == Some(&b'*') {
                        prot.pop();
                    }
                    head.clear();
                    head.extend_from_slice(crate::io::fasta::id_of(full));
                    if frames.len() > 1 {
                        head.extend_from_slice(format!("_frame={f}").as_bytes());
                    }
                    if let Some(d) = crate::io::fasta::desc_of(full) {
                        head.push(b' ');
                        head.extend_from_slice(d);
                    }
                    out.fasta(&head, &prot, p.meta.width)?;
                    prot.clear();
                    prots[i] = prot;
                }
                Ok(())
            },
        )
    })?;
    Ok(out.finish()?)
}

pub fn head(ctx: &Ctx, a: &HeadArgs) -> Result<()> {
    let mut out = ctx.out()?;
    let mut w = Width::new(&a.wrap, 80);
    let mut buf = Vec::new();
    let mut left = a.number;
    if left > 0 && a.pairs {
        ctx.each_input(&a.input.files, |_, _, r| {
            if left == 0 {
                return Ok(());
            }
            reads::pairs(
                ctx,
                r,
                &mut w,
                || (),
                |_, t, m| {
                    m.write_into(t);
                    true
                },
                |p| {
                    out.put(p.text[0])?;
                    out.put(p.text[1])?;
                    left -= 1;
                    Ok(left > 0)
                },
            )
        })?;
    } else if left > 0 {
        ctx.each_input(&a.input.files, |_, _, r| {
            r.skip_counts();
            while left > 0 {
                let Some(rec) = r.next()? else { break };
                write_rec(&mut out, &rec, &mut w, &mut buf)?;
                left -= 1;
            }
            Ok(())
        })?;
    }
    Ok(out.finish()?)
}

fn read_map(path: &Path) -> Result<HashMap<Vec<u8>, Vec<u8>>> {
    let f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let mut m = HashMap::new();
    for (i, line) in BufReader::new(f).split(b'\n').enumerate() {
        let line = line?;
        let mut toks = line
            .split(|b| b.is_ascii_whitespace())
            .filter(|t| !t.is_empty());
        match (toks.next(), toks.next()) {
            (Some(a), Some(b)) => {
                m.insert(a.to_vec(), b.to_vec());
            }
            (None, _) => {}
            (Some(_), None) => bail!("{}:{}: expected two columns", path.display(), i + 1),
        }
    }
    Ok(m)
}

pub fn rename(ctx: &Ctx, a: &RenameArgs) -> Result<()> {
    if a.map.is_none() && a.prefix.is_none() && !a.number && !a.id_only && a.regex.is_none() {
        bail!("nothing to do: give -m FILE, -p PREFIX, -N, -i and/or -e REGEX -r STR");
    }
    let re = a.regex.as_deref().map(compile).transpose()?;
    // the replacement around each {nr}, each part expanded on its own (so
    // `$1{nr}` stays group 1 then the number)
    let parts: Vec<&[u8]> = a
        .replace
        .as_deref()
        .unwrap_or("")
        .split("{nr}")
        .map(str::as_bytes)
        .collect();
    let map = a.map.as_deref().map(read_map).transpose()?;
    let prefix = a.prefix.as_deref().unwrap_or("").as_bytes();
    let mut out = ctx.out()?;
    let mut n = 0u64;
    let mut unmapped = 0u64;
    let mut id = Vec::new();
    ctx.each_input(&a.input.files, |_, _, r| {
        r.skip_counts();
        while let Some(rec) = r.next()? {
            n += 1;
            let head = match &re {
                Some(re) => re.replace_all(rec.head, |c: &regex::bytes::Captures| {
                    let mut v = Vec::new();
                    for (i, part) in parts.iter().enumerate() {
                        if i > 0 {
                            v.extend_from_slice(itoa::Buffer::new().format(n).as_bytes());
                        }
                        c.expand(part, &mut v);
                    }
                    v
                }),
                None => std::borrow::Cow::Borrowed(rec.head),
            };
            let old = id_of(&head);
            id.clear();
            id.extend_from_slice(prefix);
            if a.number {
                id.extend_from_slice(itoa::Buffer::new().format(n).as_bytes());
            } else if let Some(m) = &map {
                match m.get(old) {
                    Some(new) => id.extend_from_slice(new),
                    None => {
                        if a.strict {
                            bail!("ID '{}' is not in the map", String::from_utf8_lossy(old));
                        }
                        unmapped += 1;
                        id.extend_from_slice(old);
                    }
                }
            } else {
                id.extend_from_slice(old);
            }
            let desc = if a.id_only { None } else { desc_of(&head) };
            if let Some(q) = rec.qual {
                if let Some(d) = desc {
                    id.push(b' ');
                    id.extend_from_slice(d);
                }
                out.fastq(&id, rec.raw, q)?;
                continue;
            }
            out.header(&id, desc)?;
            if !rec.raw.is_empty() {
                out.put(rec.raw)?;
                if rec.raw.last() != Some(&b'\n') {
                    out.byte(b'\n')?;
                }
            }
        }
        Ok(())
    })?;
    if map.is_some() && unmapped > 0 {
        mmio::log::step!("{unmapped} record(s) not in the map kept their IDs");
    }
    Ok(out.finish()?)
}

/// Start of the lexicographically least rotation (two-pointer algorithm, O(n)).
pub fn least_rotation(s: &[u8]) -> usize {
    let n = s.len();
    if n < 2 {
        return 0;
    }
    let (mut i, mut j, mut k) = (0usize, 1usize, 0usize);
    while i < n && j < n && k < n {
        let a = s[(i + k) % n];
        let b = s[(j + k) % n];
        if a == b {
            k += 1;
            continue;
        }
        if a > b {
            i += k + 1;
        } else {
            j += k + 1;
        }
        if i == j {
            j += 1;
        }
        k = 0;
    }
    i.min(j)
}

fn rotated(s: &[u8], at: usize) -> Vec<u8> {
    let mut v = Vec::with_capacity(s.len());
    v.extend_from_slice(&s[at..]);
    v.extend_from_slice(&s[..at]);
    v
}

/// Canonical rotation over both strands; ties prefer the forward strand.
pub fn min_rotation(s: &[u8]) -> Vec<u8> {
    let f = rotated(s, least_rotation(s));
    let rc = seq::revcomp_of(s);
    let r = rotated(&rc, least_rotation(&rc));
    if r < f {
        r
    } else {
        f
    }
}

pub fn min(ctx: &Ctx, a: &WrapFiles) -> Result<()> {
    let mut out = ctx.out()?;
    let mut w = Width::new(&a.wrap, 80);
    let mut buf = Vec::new();
    ctx.each_input(&a.input.files, |_, _, r| {
        while let Some(rec) = r.next()? {
            let width = w.for_raw(rec.raw);
            rec.clean_seq(&mut buf);
            let m = min_rotation(&buf);
            out.fasta(rec.head, &m, width)?;
        }
        Ok(())
    })?;
    Ok(out.finish()?)
}

/// Per-sequence starts for `rotate -f`: ID -> (1-based position, minus strand).
fn read_starts(path: &Path) -> Result<HashMap<Vec<u8>, (u64, bool)>> {
    let f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let mut m = HashMap::new();
    for (i, line) in BufReader::new(f).split(b'\n').enumerate() {
        let line = line?;
        let toks: Vec<&[u8]> = line
            .split(|b| b.is_ascii_whitespace())
            .filter(|t| !t.is_empty())
            .collect();
        if toks.is_empty() || toks[0].starts_with(b"#") {
            continue;
        }
        let bad = || format!("{}:{}: expected ID POS [STRAND]", path.display(), i + 1);
        let pos = toks
            .get(1)
            .and_then(|t| std::str::from_utf8(t).ok())
            .and_then(|t| crate::util::parse_pos(t).ok())
            .filter(|&p| p > 0)
            .with_context(bad)?;
        let minus = match toks.get(2).copied() {
            None | Some(b"+") | Some(b".") => false,
            Some(b"-") => true,
            Some(_) => bail!(bad()),
        };
        m.insert(toks[0].to_vec(), (pos, minus));
    }
    Ok(m)
}

/// First match of any pattern in a circular sequence of classes, as
/// (position, pattern index): the earliest start, ties to the lower index.
fn first_match(cls: &mut Vec<u8>, pats: &[Vec<u8>]) -> Option<(usize, usize)> {
    let len = cls.len();
    let longest = pats.iter().map(|p| p.len()).max().unwrap_or(0);
    if len == 0 || longest == 0 {
        return None;
    }
    // wrap: the first bases again after the last (as often as needed for
    // a motif longer than the sequence)
    let extra = longest - 1;
    for i in 0..extra {
        let b = cls[i % len];
        cls.push(b);
    }
    let n = cls.len();
    cls.resize(n + longest + 32, 0);
    let mut best: Option<(usize, usize)> = None;
    seq::motif_scan(cls, n, pats, |k, j, bits| {
        let i = j + bits.trailing_zeros() as usize;
        if i < len && best.is_none_or(|b| (i, k) < b) {
            best = Some((i, k));
        }
    });
    cls.truncate(len);
    best
}

pub fn rotate(ctx: &Ctx, a: &RotateArgs) -> Result<()> {
    let pos = a
        .position
        .as_deref()
        .map(crate::util::parse_pos)
        .transpose()?;
    if pos == Some(0) {
        bail!("positions are 1-based");
    }
    let starts = a.file.as_deref().map(read_starts).transpose()?;
    let mut pats: Vec<Vec<u8>> = Vec::new();
    let mut mlen = 0;
    if let Some(m) = &a.motif {
        let up = m.trim().to_ascii_uppercase().into_bytes();
        if up.is_empty() {
            bail!("empty motif");
        }
        mlen = up.len();
        pats.push(seq::motif_classes(&up)?);
        if a.both_strands {
            pats.push(seq::motif_classes(&seq::revcomp_of(&up))?);
        }
    }
    let mut out = ctx.out()?;
    let mut w = Width::new(&a.wrap, 80);
    let (mut buf, mut cls) = (Vec::new(), Vec::new());
    let mut track = Vec::new();
    let (mut missed, mut n) = (0u64, 0u64);
    ctx.each_input(&a.input.files, |_, _, r| {
        while let Some(rec) = r.next()? {
            n += 1;
            let width = w.for_raw(rec.raw);
            rec.clean_seq(&mut buf);
            let len = buf.len();
            // the new first base (0-based, old coordinates) and strand
            let to: Option<(usize, bool)> = if len == 0 {
                None
            } else if let Some(p) = pos {
                if p as usize > len {
                    bail!(
                        "--position {p} is past the end of {} ({len} bases)",
                        String::from_utf8_lossy(rec.id())
                    );
                }
                Some((p as usize - 1, false))
            } else if let Some(m) = &starts {
                match m.get(rec.id()) {
                    Some(&(p, minus)) => {
                        if p as usize > len {
                            bail!(
                                "start {p} is past the end of {} ({len} bases)",
                                String::from_utf8_lossy(rec.id())
                            );
                        }
                        Some((p as usize - 1, minus))
                    }
                    None => None,
                }
            } else {
                cls.clear();
                seq::strip_classify(rec.raw, &mut cls);
                // on '-', the motif's first base is the complement of the
                // last base it covers
                first_match(&mut cls, &pats).map(|(i, k)| match k {
                    0 => (i, false),
                    _ => ((i + mlen - 1) % len, true),
                })
            };
            let Some((at, minus)) = to else {
                if len > 0 {
                    missed += 1;
                }
                out.fasta(rec.head, &buf, width)?;
                if a.track {
                    track.push((rec.id().to_vec(), 1, '+', len));
                }
                continue;
            };
            let s = if minus {
                let mut v = rotated(&buf, (at + 1) % len);
                seq::revcomp(&mut v);
                v
            } else {
                rotated(&buf, at)
            };
            out.fasta(rec.head, &s, width)?;
            if a.track {
                track.push((
                    rec.id().to_vec(),
                    at + 1,
                    if minus { '-' } else { '+' },
                    len,
                ));
            }
        }
        Ok(())
    })?;
    out.finish()?;
    if a.track {
        use std::io::Write;
        let mut e = std::io::stderr().lock();
        for (id, at, st, len) in track {
            e.write_all(&id)?;
            writeln!(e, "\t{at}\t{st}\t{len}")?;
        }
    }
    if missed > 0 {
        let why = if a.motif.is_some() {
            "had no motif match"
        } else {
            "were not in the start file"
        };
        mmio::log::warn!("{missed} of {n} sequence(s) {why}; written unchanged");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn first_match_wraps_and_picks_earliest() {
        let cl = |s: &[u8]| {
            let mut v = Vec::new();
            seq::strip_classify(s, &mut v);
            v
        };
        let p = |s: &[u8]| crate::seq::motif_classes(s).unwrap();
        // across the origin: "GAT" starts at the last base
        let mut c = cl(b"ATCCCCG");
        assert_eq!(first_match(&mut c, &[p(b"GAT")]), Some((6, 0)));
        assert_eq!(c.len(), 7);
        let mut c = cl(b"CCATGCCCATG");
        assert_eq!(first_match(&mut c, &[p(b"ATG"), p(b"CAT")]), Some((1, 1)));
        let mut c = cl(b"CCCC");
        assert_eq!(first_match(&mut c, &[p(b"ATG")]), None);
        // motif longer than the sequence
        let mut c = cl(b"AC");
        assert_eq!(first_match(&mut c, &[p(b"CACA")]), Some((1, 0)));
    }

    fn naive(s: &[u8]) -> Vec<u8> {
        (0..s.len().max(1))
            .map(|i| rotated(s, i.min(s.len())))
            .min()
            .unwrap()
    }

    #[test]
    fn least_rotation_matches_naive() {
        let cases: &[&[u8]] = &[
            b"",
            b"A",
            b"BA",
            b"CABAB",
            b"AAAA",
            b"ABAB",
            b"GATTACAGATTACA",
            b"bbaab",
        ];
        for s in cases {
            assert_eq!(rotated(s, least_rotation(s)), naive(s), "{:?}", s);
        }
        let mut x = 7u32;
        for len in 1..60 {
            let s: Vec<u8> = (0..len)
                .map(|_| {
                    x = x.wrapping_mul(1103515245).wrapping_add(12345);
                    b"ACGT"[(x >> 16) as usize % 4]
                })
                .collect();
            assert_eq!(rotated(&s, least_rotation(&s)), naive(&s));
        }
    }

    #[test]
    fn frames() {
        assert_eq!(parse_frames("6").unwrap().len(), 6);
        assert_eq!(parse_frames("1,-1").unwrap(), vec![1, -1]);
        assert!(parse_frames("4").is_err());
    }
}
