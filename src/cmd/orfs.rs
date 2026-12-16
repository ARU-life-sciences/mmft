//! `mmft orfs`: open reading frames on both strands, as EMBOSS getorf finds
//! them (same ORFs, positions, numbering and order), as proteins,
//! nucleotides or BED.

use super::{Ctx, Files};
use crate::io::fasta::{desc_of, id_of};
use crate::seq;
use crate::translate::{Code, STARTS, TABLES};
use anyhow::{bail, Result};
use clap::Args;
use std::io::Write;

#[derive(Args, Debug)]
#[command(
    after_help = "ORFs are found as EMBOSS getorf finds them: in each frame from one stop codon \
to the next (with --start, from a start codon to the next stop), including those running off \
either end of a sequence. Positions are 1-based and leave out the stop codon; ORFs are numbered \
ID_1, ID_2, ... per sequence, forward strand first, in the order getorf writes them. Headers \
read '>ID_N [START - END] DESCRIPTION', with '(REVERSE SENSE)' and START > END on the reverse \
strand, and '(ORF crosses the breakpoint)' with END past the length for one across the origin \
of a circular sequence (so in BED too, as `mmft extract -c -b` takes it). The minimum and \
maximum lengths are in nucleotides, stop not counted (for proteins, a third of them, rounded \
down). -T 0 is the standard code with ATG as its only start (getorf's default); any other -T is \
that NCBI table with all its start codons.

The output is getorf's byte for byte, except: a header without a description has no trailing \
space; an ambiguous codon gives an amino acid, or is a stop, only when every reading of it \
agrees (EMBOSS has some wrong: TRR is a stop though TGG is W, MGA is X though both readings are \
R); '-' counts as a position (getorf drops it); bases are written as read (getorf writes U as \
T); and on a circular sequence a frame with no stop codon is reported for frame 3 too, and as \
nucleotides with -n.

Examples:
  mmft orfs genome.fa > orfs.faa                 stop-to-stop ORFs of >= 30 nt, as proteins
  mmft orfs -s -m 300 genome.fa > orfs.faa       ATG-to-stop ORFs of >= 300 nt (100 codons)
  mmft orfs -s -T 11 -n plasmid.fa               start-to-stop with bacterial starts, as nucleotides
  mmft orfs -b -m 150 asm.fa > orfs.bed          BED6 of ORFs, name ID_N, strand +/-
  mmft orfs -c -s -T 11 chloroplast.fa           circular: ORFs may run across the origin"
)]
pub struct OrfsArgs {
    #[command(flatten)]
    pub input: Files,
    /// From a start codon to a stop codon (getorf -find 1 / 3) [default: stop to stop]
    #[arg(short = 's', long)]
    pub start: bool,
    /// Nucleotide sequences of the ORFs, not their translations (getorf -find 2 / 3)
    #[arg(short = 'n', long)]
    pub nucleotide: bool,
    /// BED6 of the ORFs instead of sequences: 0-based, name ID_N, strand +/-
    #[arg(short = 'b', long, conflicts_with_all = ["nucleotide", "width"])]
    pub bed: bool,
    /// Minimum ORF length in nucleotides, stop not counted
    #[arg(short = 'm', long, value_name = "N", default_value_t = 30)]
    pub min_len: usize,
    /// Maximum ORF length in nucleotides, stop not counted
    #[arg(short = 'M', long, value_name = "N", default_value_t = 1_000_000)]
    pub max_len: usize,
    /// Genetic code: 0 = standard with ATG as the only start; else an NCBI table and its starts
    #[arg(short = 'T', long, value_name = "ID", default_value_t = 0)]
    pub table: u8,
    /// Translate a start codon as its own amino acid, not M (getorf -nomethionine)
    #[arg(long)]
    pub no_met: bool,
    /// Sequences are circular: ORFs may run across the origin (getorf -circular)
    #[arg(short = 'c', long)]
    pub circular: bool,
    /// Forward strand only (getorf -noreverse)
    #[arg(short = 'F', long)]
    pub forward: bool,
    /// Residues per output line (0 = one line)
    #[arg(short = 'w', long, value_name = "N", default_value_t = 60)]
    pub width: usize,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    Start,
    Stop,
    Other,
}

/// A genetic code with its start codons, typing codons as getorf does.
struct Codons {
    code: Code,
    /// by unambiguous TCAG index; an ambiguous codon is never a start
    starts: [bool; 64],
}

/// T/U, C, A, G (either case) -> 0..3; anything else 4.
static TCAG: [u8; 256] = {
    let mut t = [4u8; 256];
    let p: [(u8, u8); 5] = [(b'T', 0), (b'U', 0), (b'C', 1), (b'A', 2), (b'G', 3)];
    let mut i = 0;
    while i < p.len() {
        t[p[i].0 as usize] = p[i].1;
        t[(p[i].0 + 32) as usize] = p[i].1;
        i += 1;
    }
    t
};

impl Codons {
    fn new(table: u8) -> Result<Codons> {
        let id = if table == 0 { 1 } else { table };
        let code = Code::new(id)?;
        let mut starts = [false; 64];
        if table == 0 {
            starts[2 * 16 + 3] = true; // ATG
        } else {
            let s = STARTS
                .iter()
                .find(|t| t.0 == id)
                .expect("every table has starts")
                .1;
            for (i, &c) in s.iter().enumerate() {
                starts[i] = c == b'M';
            }
        }
        Ok(Codons { code, starts })
    }

    /// The codon at `c[..3]`: a start (checked first, as getorf does), a
    /// stop, or neither; and its amino acid.
    #[inline]
    fn kind(&self, c: &[u8]) -> (Kind, u8) {
        let aa = self.code.aa(c);
        let (a, b, d) = (
            TCAG[c[0] as usize],
            TCAG[c[1] as usize],
            TCAG[c[2] as usize],
        );
        if (a | b | d) < 4 && self.starts[(a as usize) * 16 + (b as usize) * 4 + d as usize] {
            (Kind::Start, aa)
        } else if aa == b'*' {
            (Kind::Stop, aa)
        } else {
            (Kind::Other, aa)
        }
    }
}

/// What to find and report.
struct Find<'a> {
    codons: &'a Codons,
    start: bool,
    nuc: bool,
    /// sizes in the units of the output (codons for proteins)
    min: usize,
    max: usize,
    met: bool,
    circular: bool,
}

impl Find<'_> {
    fn grow(&self, cur: &mut Vec<u8>, s: &[u8], pos: usize, aa: u8) {
        if self.nuc {
            cur.extend_from_slice(&s[pos..pos + 3]);
        } else {
            cur.push(aa);
        }
    }

    fn fits(&self, cur: &[u8]) -> bool {
        cur.len() >= self.min && cur.len() <= self.max
    }

    /// getorf's scan of one strand `s` (for a circular sequence, three copies
    /// of it, `len` being one copy's length): `emit(start, end, orf)` for
    /// each ORF, with 0-based positions in `s`, `end` inclusive (and -1 for
    /// an empty ORF at the start).
    fn scan(&self, s: &[u8], len: usize, emit: &mut impl FnMut(i64, i64, &[u8])) {
        let seqlen = s.len();
        let open = !(self.circular || self.start);
        let mut orf = [open; 3];
        let mut last = [false; 3];
        let mut got_stop = [false; 3];
        let mut start: [usize; 3] = [0, 1, 2];
        let mut cur: [Vec<u8>; 3] = Default::default();
        for pos in 0..seqlen.saturating_sub(2) {
            let (kind, aa) = self.codons.kind(&s[pos..pos + 3]);
            let f = pos % 3;
            if last[f] {
                continue;
            }
            // the frame's last whole codon
            let at_end = pos + 5 >= seqlen;
            if !self.start {
                if kind == Kind::Stop {
                    got_stop[f] = true;
                }
                if kind == Kind::Stop || at_end {
                    if kind != Kind::Stop {
                        self.grow(&mut cur[f], s, pos, aa);
                    }
                    if orf[f] {
                        if self.fits(&cur[f]) {
                            let end = if kind == Kind::Stop {
                                pos as i64 - 1
                            } else {
                                pos as i64 + 2
                            };
                            emit(start[f] as i64, end, &cur[f]);
                        }
                        cur[f].clear();
                    }
                    if self.circular && pos >= len {
                        orf[f] = false;
                        last[f] = true;
                        if last.iter().all(|&l| l) {
                            break;
                        }
                    } else {
                        orf[f] = true;
                        start[f] = pos + 3;
                    }
                } else if orf[f] {
                    self.grow(&mut cur[f], s, pos, aa);
                }
            } else if kind == Kind::Start && !orf[f] {
                if pos < len {
                    cur[f].clear();
                    orf[f] = true;
                    start[f] = pos;
                    self.grow(&mut cur[f], s, pos, if self.met { b'M' } else { aa });
                }
            } else if kind == Kind::Stop {
                if orf[f] {
                    orf[f] = false;
                    if self.fits(&cur[f]) {
                        emit(start[f] as i64, pos as i64 - 1, &cur[f]);
                    }
                }
                if self.circular && pos >= len {
                    last[f] = true;
                    if last.iter().all(|&l| l) {
                        break;
                    }
                }
                cur[f].clear();
            } else if at_end {
                if orf[f] {
                    orf[f] = false;
                    self.grow(&mut cur[f], s, pos, aa);
                    if self.fits(&cur[f]) {
                        emit(start[f] as i64, pos as i64 + 2, &cur[f]);
                    }
                }
                if self.circular && pos >= len {
                    last[f] = true;
                    if last.iter().all(|&l| l) {
                        break;
                    }
                }
                cur[f].clear();
            } else if orf[f] {
                self.grow(&mut cur[f], s, pos, aa);
            }
        }
        // A frame of a circular sequence with no stop codon is reported as
        // getorf reports it: the frame from its first base to the end of
        // the three copies, translated with any dangling bases (two give
        // the amino acid they fix, if any, else X; one gives X). Unlike
        // getorf, frame 3 is kept by the same length test as the others
        // (getorf has >= for <= there), and -n gives its nucleotides
        // (getorf writes the protein).
        if self.circular && !self.start {
            for f in 0..3 {
                if got_stop[f] || seqlen <= f {
                    continue;
                }
                let all = if self.nuc {
                    s[f..].to_vec()
                } else {
                    let mut p = Vec::with_capacity((seqlen - f).div_ceil(3));
                    self.codons.code.translate(&s[f..], &mut p);
                    match (seqlen - f) % 3 {
                        2 => p.push(self.codons.code.aa(&[s[seqlen - 2], s[seqlen - 1], b'N'])),
                        1 => p.push(b'X'),
                        _ => {}
                    }
                    p
                };
                if self.fits(&all) {
                    emit(f as i64, seqlen as i64 - 1, &all);
                }
            }
        }
    }
}

/// An ORF as reported: getorf's 1-based positions (START > END on the
/// reverse strand; past the length for one across a circular origin).
struct Hit {
    s: i64,
    e: i64,
    reverse: bool,
    crosses: bool,
}

/// getorf's positions for an ORF found at `start..=end` of a strand.
fn place(start: i64, end: i64, len: i64, reverse: bool) -> Hit {
    let (mut s, mut e) = (start + 1, end + 1);
    while s > len {
        s -= len;
        e -= len;
    }
    if reverse {
        s = len - s + 1;
        e = len - e + 1;
        while e > len {
            s -= len;
            e -= len;
        }
        while e < 0 || s < 0 {
            s += len;
            e += len;
        }
    }
    Hit {
        s,
        e,
        reverse,
        crosses: s > len || e > len,
    }
}

/// Finds the ORFs of one record and writes them to `t`.
#[allow(clippy::too_many_arguments)]
fn record(
    find: &Find,
    forward_only: bool,
    bed: bool,
    width: usize,
    head: &[u8],
    bases: &[u8],
    strand: &mut Vec<u8>,
    t: &mut Vec<u8>,
) {
    let id = id_of(head);
    let desc = desc_of(head);
    let len = bases.len();
    let mut n = 0u64;
    let mut emit = |reverse: bool, start: i64, end: i64, orf: &[u8]| {
        n += 1;
        let h = place(start, end, len as i64, reverse);
        if bed {
            let (a, b) = if reverse { (h.e, h.s) } else { (h.s, h.e) };
            t.extend_from_slice(id);
            let _ = writeln!(
                t,
                "\t{}\t{}\t{}_{n}\t0\t{}",
                a - 1,
                b,
                String::from_utf8_lossy(id),
                if reverse { '-' } else { '+' }
            );
            return;
        }
        t.push(b'>');
        t.extend_from_slice(id);
        let _ = write!(t, "_{n} [{} - {}]", h.s, h.e);
        if h.reverse {
            t.extend_from_slice(b" (REVERSE SENSE)");
        }
        if h.crosses {
            t.extend_from_slice(b" (ORF crosses the breakpoint)");
        }
        if let Some(d) = desc {
            t.push(b' ');
            t.extend_from_slice(d);
        }
        t.push(b'\n');
        // an empty ORF (possible below -m 3) is a header alone, as in getorf
        if orf.is_empty() {
        } else if width == 0 {
            t.extend_from_slice(orf);
            t.push(b'\n');
        } else {
            for line in orf.chunks(width) {
                t.extend_from_slice(line);
                t.push(b'\n');
            }
        }
    };
    let copies = if find.circular { 3 } else { 1 };
    strand.clear();
    for _ in 0..copies {
        strand.extend_from_slice(bases);
    }
    find.scan(strand, len, &mut |s, e, orf| emit(false, s, e, orf));
    if !forward_only {
        seq::revcomp(strand);
        find.scan(strand, len, &mut |s, e, orf| emit(true, s, e, orf));
    }
}

/// A batch of records for a worker: headers and bases.
#[derive(Default)]
struct Batch {
    heads: Vec<Vec<u8>>,
    bases: Vec<Vec<u8>>,
}

pub fn orfs(ctx: &Ctx, a: &OrfsArgs) -> Result<()> {
    if a.table != 0 && !TABLES.iter().any(|t| t.0 == a.table) {
        let ids: Vec<String> = TABLES.iter().map(|t| t.0.to_string()).collect();
        bail!(
            "unknown genetic code {}; available: 0, {}",
            a.table,
            ids.join(", ")
        );
    }
    if a.min_len > a.max_len {
        bail!(
            "--min-len {} is more than --max-len {}",
            a.min_len,
            a.max_len
        );
    }
    let codons = Codons::new(a.table)?;
    let unit = if a.nucleotide { 1 } else { 3 };
    // BED reports the ORFs that the protein output would (getorf's sizes)
    let find = Find {
        codons: &codons,
        start: a.start,
        nuc: a.nucleotide,
        min: a.min_len / unit,
        max: a.max_len / unit,
        met: !a.no_met,
        circular: a.circular,
    };
    let width = a.width;
    let mut out = ctx.out()?;
    // records go to the workers in batches of about this many bases
    const BATCH: usize = 1 << 20;
    ctx.each_input(&a.input.files, |_, _, r| {
        crate::par::ordered(
            ctx.threads,
            || -> Result<Option<Batch>> {
                let mut b = Batch::default();
                let mut size = 0;
                while size < BATCH {
                    let Some(rec) = r.next()? else { break };
                    let mut s = Vec::with_capacity(rec.raw.len());
                    seq::strip_non_bases(rec.raw, &mut s);
                    size += s.len() + 1;
                    b.heads.push(rec.head.to_vec());
                    b.bases.push(s);
                }
                Ok((!b.heads.is_empty()).then_some(b))
            },
            Vec::new,
            |strand: &mut Vec<u8>, b: Batch| {
                let mut t = Vec::new();
                for (h, s) in b.heads.iter().zip(&b.bases) {
                    record(&find, a.forward, a.bed, width, h, s, strand, &mut t);
                }
                t
            },
            |t: Vec<u8>| Ok(out.put(&t)?),
        )
    })?;
    Ok(out.finish()?)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `record` on each `(name, bases)`, as getorf writes it (less the
    /// space getorf ends a header with when there is no description).
    fn orfs(
        recs: &[(&str, &str)],
        start: bool,
        nuc: bool,
        min: usize,
        circular: bool,
        forward_only: bool,
    ) -> String {
        let codons = Codons::new(0).unwrap();
        let unit = if nuc { 1 } else { 3 };
        let find = Find {
            codons: &codons,
            start,
            nuc,
            min: min / unit,
            max: 1_000_000 / unit,
            met: true,
            circular,
        };
        let (mut strand, mut t) = (Vec::new(), Vec::new());
        for (name, bases) in recs {
            record(
                &find,
                forward_only,
                false,
                60,
                name.as_bytes(),
                bases.as_bytes(),
                &mut strand,
                &mut t,
            );
        }
        String::from_utf8(t).unwrap()
    }

    // Expected outputs below are getorf 6.6.0's, run on the same sequences
    // with the options named.

    /// -minsize 6 -noreverse: ORFs come out in the order they end, frames
    /// interleaved, with those running off either end
    #[test]
    fn stop_to_stop_as_getorf() {
        let got = orfs(
            &[
                ("a", "ATGAAATAGCCCATGTTTGGGTAACCCATGCATGCAAATGA"),
                ("b", "CCCTTACATCAT"),
            ],
            false,
            false,
            6,
            false,
            true,
        );
        let want = ">a_1 [1 - 6]\nMK\n>a_2 [10 - 21]\nPMFG\n>a_3 [25 - 39]\nPMHAN\n>a_4 [5 - 40]\nNSPCLGNPCMQM\n\
                    >a_5 [3 - 38]\nEIAHVWVTHACK\n>b_1 [2 - 10]\nPYI\n>b_2 [3 - 11]\nLTS\n>b_3 [1 - 12]\nPLHH\n";
        assert_eq!(got, want);
    }

    /// -find 1 -minsize 3 -noreverse
    #[test]
    fn start_to_stop_as_getorf() {
        assert_eq!(
            orfs(&[("c", "CCATGAAATTTGGGTAACC")], true, false, 3, false, true),
            ">c_1 [3 - 14]\nMKFG\n"
        );
        // nothing to read in a sequence under a codon
        assert_eq!(orfs(&[("x", "AT")], false, false, 0, false, false), "");
    }

    /// -find 1 -circular -minsize 3 -noreverse: an ORF across the origin
    #[test]
    fn circular_orf_across_the_origin() {
        let got = orfs(&[("d", "GGGTAACCCATGAAA")], true, false, 3, true, true);
        assert_eq!(got, ">d_1 [10 - 18] (ORF crosses the breakpoint)\nMKG\n");
    }

    /// -circular -minsize 0: a frame with no stop is reported three times
    /// round, dangling bases translated (ATN is X, GCN is A); getorf leaves
    /// out frame 3 (its ">= maxsize" typo), mmft reports it
    #[test]
    fn circular_frames_without_stops() {
        let got = orfs(
            &[("e", "GGCGAT"), ("f", "GCAGCAGC")],
            false,
            false,
            0,
            true,
            false,
        );
        let getorf = ">e_1 [1 - 18] (ORF crosses the breakpoint)\nGDGDGD\n\
                      >e_2 [2 - 18] (ORF crosses the breakpoint)\nAMAMAX\n\
                      >e_3 [18 - 1] (REVERSE SENSE) (ORF crosses the breakpoint)\nIAIAIA\n\
                      >e_4 [17 - 1] (REVERSE SENSE) (ORF crosses the breakpoint)\nSPSPSP\n\
                      >f_1 [1 - 24] (ORF crosses the breakpoint)\nAAAQQRSS\n\
                      >f_2 [2 - 24] (ORF crosses the breakpoint)\nQQRSSAAA\n\
                      >f_3 [24 - 1] (REVERSE SENSE) (ORF crosses the breakpoint)\nAAALLRCC\n\
                      >f_4 [23 - 1] (REVERSE SENSE) (ORF crosses the breakpoint)\nLLRCCAAA\n";
        // getorf's records with frame 3 of each strand added, renumbered;
        // e.g. e's reverse strand three times round is ATCGCC ATCGCC ATCGCC,
        // so from its third base CGC CAT CGC CAT CGC C = RHRHRX
        let frame3 = |name: &str, n: usize, fwd: &str, rev: &str, len: usize| {
            vec![
                format!(
                    ">{name}_{n} [3 - {}] (ORF crosses the breakpoint)\n{fwd}\n",
                    3 * len
                ),
                format!(
                    ">{name}_{} [{} - 1] (REVERSE SENSE) (ORF crosses the breakpoint)\n{rev}\n",
                    n + 3,
                    3 * len - 2
                ),
            ]
        };
        let g: Vec<&str> = getorf.split_inclusive('\n').collect();
        let renum = |l: &str, from: &str, to: &str| l.replacen(from, to, 1);
        let (e3, f3) = (
            frame3("e", 3, "RWRWRX", "RHRHRX", 6),
            frame3("f", 3, "SSAAAQQX", "CCAAALLX", 8),
        );
        let mut want = String::new();
        for (k, pair) in [(0, &e3), (8, &f3)] {
            let name = if k == 0 { "e" } else { "f" };
            want += &g[k..k + 4].concat();
            want += &pair[0];
            want += &renum(
                &g[k + 4..k + 6].concat(),
                &format!(">{name}_3 "),
                &format!(">{name}_4 "),
            );
            want += &renum(
                &g[k + 6..k + 8].concat(),
                &format!(">{name}_4 "),
                &format!(">{name}_5 "),
            );
            want += &pair[1];
        }
        assert_eq!(got, want);
    }

    /// a header alone for an empty ORF, as getorf writes it
    #[test]
    fn empty_orf_is_a_header() {
        assert_eq!(
            orfs(&[("g", "TAATAA")], false, false, 0, false, true),
            ">g_1 [1 - 0]\n>g_2 [2 - 4]\nN\n>g_3 [3 - 5]\nI\n>g_4 [4 - 3]\n"
        );
    }
}
