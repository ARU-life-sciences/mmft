//! Open reading frames on both strands of a sequence, as EMBOSS getorf
//! finds them.
//!
//! A [`Finder`] holds what to look for ([`Options`]: start-to-stop or
//! stop-to-stop, lengths, genetic code, circular) and finds the ORFs of
//! one sequence at a time: [`Finder::find`] returns them as [`Orf`]s, and
//! [`Finder::each`] hands them to a function without copying their
//! sequences. The ORFs, their order and their sequences are those of
//! [getorf](https://emboss.sourceforge.net/apps/release/6.6/emboss/apps/getorf.html)
//! 6.6.0, as `mmft orfs` writes them, with two differences: an ambiguous
//! codon gives an amino acid, or is a stop, only when every reading of it
//! agrees (getorf translates TRR as a stop though TGG is W); and on a
//! circular sequence a frame without a stop codon is reported for frame 3
//! too.
//!
//! Coordinates are 0-based and half-open on the forward strand, whichever
//! strand the ORF is on, and leave out the stop codon. An ORF across the
//! origin of a circular sequence ends past the sequence's length
//! ([`Orf::end`] > length), as `mmft extract -c` takes it.
//!
//! ```
//! use mmft::orfs::{Finder, Options};
//!
//! // ATG to stop, at least 3 codons, forward strand only
//! let opts = Options { start: true, min_len: 9, forward_only: true, ..Options::default() };
//! let finder = Finder::new(opts)?;
//! let orfs = finder.find(b"CCATGAAATTTGGGTAACC");
//! assert_eq!(orfs.len(), 1);
//! assert_eq!((orfs[0].start, orfs[0].end, orfs[0].reverse), (2, 14, false));
//! assert_eq!(&orfs[0].seq[..], b"MKFG");
//! # Ok::<(), anyhow::Error>(())
//! ```

use crate::seq;
use crate::translate::{Code, STARTS, TABLES};
use anyhow::{bail, Result};
use std::borrow::Cow;

/// What [`Finder`] looks for. The defaults are getorf's: stop-to-stop ORFs
/// of at least 30 nucleotides on both strands, as proteins, in the standard
/// code with ATG as the only start.
///
/// ```
/// // start-to-stop ORFs of at least 100 codons, bacterial code and starts
/// let opts = mmft::orfs::Options {
///     start: true,
///     min_len: 300,
///     table: 11,
///     ..Default::default()
/// };
/// assert!(opts.methionine);
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Options {
    /// From a start codon to the next stop codon (getorf `-find 1`). When
    /// false (the default), from one stop codon to the next, including the
    /// stretches running off either end of the sequence (getorf `-find 0`).
    pub start: bool,
    /// [`Orf::seq`] holds the ORF's nucleotides rather than its translation
    /// (getorf `-find 2` and `3`). The length limits then count
    /// nucleotides rather than whole codons, which can change which short
    /// ORFs at the ends of a sequence are kept, as in getorf.
    pub nucleotide: bool,
    /// Minimum ORF length in nucleotides, stop codon not counted (default
    /// 30). For proteins the limit is a third of it, rounded down.
    pub min_len: usize,
    /// Maximum ORF length in nucleotides, stop codon not counted (default
    /// 1,000,000). For proteins the limit is a third of it, rounded down.
    pub max_len: usize,
    /// Genetic code: 0 (the default) is the standard code with ATG as its
    /// only start, as getorf's default; any other value is that NCBI table
    /// with all its start codons ([`crate::translate::TABLES`]).
    pub table: u8,
    /// Translate a start codon as M (true, the default). When false, a
    /// start codon is translated as its own amino acid (getorf
    /// `-nomethionine`). Only start-to-stop ORFs begin with one.
    pub methionine: bool,
    /// The sequence is circular: ORFs may run across the origin (getorf
    /// `-circular`).
    pub circular: bool,
    /// The forward strand only (getorf `-noreverse`).
    pub forward_only: bool,
}

impl Default for Options {
    fn default() -> Options {
        Options {
            start: false,
            nucleotide: false,
            min_len: 30,
            max_len: 1_000_000,
            table: 0,
            methionine: true,
            circular: false,
            forward_only: false,
        }
    }
}

/// An open reading frame found by [`Finder`].
///
/// The coordinates are 0-based and half-open on the forward strand, on
/// either strand, without the stop codon: `bases[start..end]` is the ORF on
/// the forward strand (reverse-complement it for one with `reverse` set).
/// For an ORF across the origin of a circular sequence, `end` is past the
/// sequence's length (and `start` is below it), and the ORF reads on round
/// the origin: base `i` of the span is `bases[i % len]`. An ORF with no stop
/// codon in its frame runs round up to three times, as getorf reports it.
/// A stop-to-stop ORF can be empty (two stop codons in a row, with a
/// minimum length of 0), with `start == end`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Orf<'a> {
    /// First base, 0-based, on the forward strand.
    pub start: usize,
    /// One past the last base, on the forward strand; past the sequence's
    /// length for an ORF across the origin.
    pub end: usize,
    /// On the reverse strand.
    pub reverse: bool,
    /// The ORF's translation, or with [`Options::nucleotide`] its bases as
    /// they read on its strand. The stop codon is left out. Borrowed from
    /// the [`Finder`]'s working buffers in [`Finder::each`]; owned from
    /// [`Finder::find`].
    pub seq: Cow<'a, [u8]>,
}

impl Orf<'_> {
    /// The same ORF owning its sequence, to keep beyond the callback of
    /// [`Finder::each`].
    pub fn into_owned(self) -> Orf<'static> {
        Orf {
            start: self.start,
            end: self.end,
            reverse: self.reverse,
            seq: Cow::Owned(self.seq.into_owned()),
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    Start,
    Stop,
    Other,
}

/// A genetic code with its start codons, typing codons as getorf does.
#[derive(Clone, Debug)]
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

/// Fails, naming the codes there are, unless `table` is 0 or an NCBI table.
pub(crate) fn check_table(table: u8) -> Result<()> {
    if table != 0 && !TABLES.iter().any(|t| t.0 == table) {
        let ids: Vec<String> = TABLES.iter().map(|t| t.0.to_string()).collect();
        bail!(
            "unknown genetic code {}; available: 0, {}",
            table,
            ids.join(", ")
        );
    }
    Ok(())
}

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

/// Finds the open reading frames of sequences, as EMBOSS getorf does.
///
/// Build one with [`Finder::new`], then call [`Finder::find`] or
/// [`Finder::each`] on each sequence. A `Finder` is `Send` and `Sync`, so
/// threads can share one. Finding is linear in the sequence's length (three
/// times its length for a circular one) and keeps a copy of the sequence
/// while it works.
#[derive(Clone, Debug)]
pub struct Finder {
    codons: Codons,
    start: bool,
    nuc: bool,
    /// sizes in the units of the output (codons for proteins)
    min: usize,
    max: usize,
    met: bool,
    circular: bool,
    forward_only: bool,
}

impl Finder {
    /// A finder for the ORFs that `opts` describes.
    ///
    /// # Errors
    ///
    /// When [`Options::table`] is neither 0 nor an NCBI genetic code (the
    /// message lists those there are), or [`Options::min_len`] is more than
    /// [`Options::max_len`].
    ///
    /// # Examples
    ///
    /// ```
    /// use mmft::orfs::{Finder, Options};
    ///
    /// let finder = Finder::new(Options { table: 11, ..Options::default() })?;
    /// let err = Finder::new(Options { table: 7, ..Options::default() }).unwrap_err();
    /// assert!(err.to_string().contains("unknown genetic code 7"));
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn new(opts: Options) -> Result<Finder> {
        check_table(opts.table)?;
        if opts.min_len > opts.max_len {
            bail!(
                "min_len {} is more than max_len {}",
                opts.min_len,
                opts.max_len
            );
        }
        let unit = if opts.nucleotide { 1 } else { 3 };
        Ok(Finder {
            codons: Codons::new(opts.table)?,
            start: opts.start,
            nuc: opts.nucleotide,
            min: opts.min_len / unit,
            max: opts.max_len / unit,
            met: opts.methionine,
            circular: opts.circular,
            forward_only: opts.forward_only,
        })
    }

    /// The ORFs of one sequence, in getorf's order: forward strand first,
    /// then reverse, each in the order in which the ORFs end along that
    /// strand, frames interleaved (`mmft orfs` numbers them in this order).
    ///
    /// `bases` is the sequence without line breaks, as
    /// [`Record::bases`](crate::Record::bases) gives it, in either case. A
    /// codon with a base other than A, C, G, T or U is translated only where
    /// every reading of it agrees (else X), and is a stop only when every
    /// reading is one.
    ///
    /// # Examples
    ///
    /// ```
    /// use mmft::orfs::{Finder, Options};
    ///
    /// // stop to stop, at least 2 codons, both strands
    /// let finder = Finder::new(Options { min_len: 6, ..Options::default() })?;
    /// let orfs = finder.find(b"ATGAAATAGCCC");
    /// let got: Vec<(usize, usize, bool, &[u8])> =
    ///     orfs.iter().map(|o| (o.start, o.end, o.reverse, &o.seq[..])).collect();
    /// assert_eq!(got[0], (0, 6, false, &b"MK"[..])); // ATG AAA, then TAG
    /// assert!(got.iter().any(|o| o.2)); // and some on the reverse strand
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn find(&self, bases: &[u8]) -> Vec<Orf<'static>> {
        let mut v = Vec::new();
        self.each(bases, |o| v.push(o.into_owned()));
        v
    }

    /// Calls `f` with each ORF of one sequence, in the order of
    /// [`Finder::find`], without copying the ORFs' sequences.
    ///
    /// # Examples
    ///
    /// ```
    /// use mmft::orfs::{Finder, Options};
    ///
    /// // ATG-to-stop ORFs of a circular sequence: ATG AAA GGG across the
    /// // origin, and on the reverse strand one with no stop codon, which
    /// // getorf reports three times round
    /// let opts = Options { start: true, circular: true, min_len: 0, ..Options::default() };
    /// let finder = Finder::new(opts)?;
    /// let mut found = Vec::new();
    /// finder.each(b"GGGTAACCCATGAAA", |orf| found.push((orf.reverse, orf.seq.len())));
    /// assert_eq!(found, [(false, 3), (true, 13)]);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn each(&self, bases: &[u8], mut f: impl FnMut(Orf<'_>)) {
        let len = bases.len() as i64;
        let mut strand = Vec::new();
        self.scan_record(bases, &mut strand, &mut |reverse, s, e, orf| {
            let (start, end) = span(&place(s, e, len, reverse), len);
            f(Orf {
                start,
                end,
                reverse,
                seq: Cow::Borrowed(orf),
            })
        });
    }

    /// Both strands of one sequence: `emit(reverse, start, end, orf)` for
    /// each ORF, with 0-based positions on its strand (see `scan`), in
    /// getorf's order. `strand` is working space.
    pub(crate) fn scan_record(
        &self,
        bases: &[u8],
        strand: &mut Vec<u8>,
        emit: &mut impl FnMut(bool, i64, i64, &[u8]),
    ) {
        let len = bases.len();
        let copies = if self.circular { 3 } else { 1 };
        strand.clear();
        for _ in 0..copies {
            strand.extend_from_slice(bases);
        }
        self.scan(strand, len, &mut |s, e, orf| emit(false, s, e, orf));
        if !self.forward_only {
            seq::revcomp(strand);
            self.scan(strand, len, &mut |s, e, orf| emit(true, s, e, orf));
        }
    }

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
        // (getorf has >= for <= there), and nucleotide output gives its
        // nucleotides (getorf writes the protein).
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

/// An ORF as getorf reports it: 1-based positions (START > END on the
/// reverse strand; past the length for one across a circular origin, which
/// getorf's header marks "(ORF crosses the breakpoint)").
pub(crate) struct Hit {
    pub(crate) s: i64,
    pub(crate) e: i64,
    pub(crate) reverse: bool,
}

/// getorf's positions for an ORF found at `start..=end` of a strand.
pub(crate) fn place(start: i64, end: i64, len: i64, reverse: bool) -> Hit {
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
    Hit { s, e, reverse }
}

/// The 0-based, half-open forward-strand span of an ORF that getorf places
/// at `h`. getorf writes END 0 for a reverse-strand ORF whose last base is
/// the sequence's last base reached across the origin; that is base `len`,
/// so the span is moved up by `len` and ends past the length.
pub(crate) fn span(h: &Hit, len: i64) -> (usize, usize) {
    let (mut a, mut b) = if h.reverse { (h.e, h.s) } else { (h.s, h.e) };
    if a < 1 {
        a += len;
        b += len;
    }
    ((a - 1) as usize, b as usize)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// getorf's END 0 (`mmft orfs -c` on CCGGGTCGTTAC: `[8 - 0] (REVERSE
    /// SENSE)`, CGACCCGGG) is base 12 then 1-8 of the forward strand.
    #[test]
    fn end_zero_crosses_the_origin() {
        let s = b"CCGGGTCGTTAC";
        let opts = Options {
            nucleotide: true,
            circular: true,
            min_len: 0,
            ..Options::default()
        };
        let orfs = Finder::new(opts).unwrap().find(s);
        let o = orfs
            .iter()
            .find(|o| o.reverse && &o.seq[..] == b"CGACCCGGG")
            .unwrap();
        assert_eq!((o.start, o.end), (11, 20));
        // three copies round, the forward bases of the span are the ORF's
        let mut fwd = s.repeat(2)[o.start..o.end].to_vec();
        seq::revcomp(&mut fwd);
        assert_eq!(fwd, o.seq.as_ref());
    }

    /// Every ORF's span holds its bases: the reverse complement of the
    /// forward bases for reverse-strand ones, round the origin when circular.
    #[test]
    fn spans_hold_the_orfs() {
        let mut rng = crate::util::Rng::new(7);
        for _ in 0..3000 {
            let n = 1 + rng.below(30) as usize;
            let s: Vec<u8> = (0..n).map(|_| b"ACGT"[rng.below(4) as usize]).collect();
            let opts = Options {
                nucleotide: true,
                start: rng.below(2) == 1,
                circular: rng.below(2) == 1,
                min_len: 0,
                ..Options::default()
            };
            let circular = opts.circular;
            let finder = Finder::new(opts).unwrap();
            let three = s.repeat(3);
            for o in finder.find(&s) {
                assert!(o.start <= o.end && o.start < n.max(1), "{o:?}");
                if !circular {
                    assert!(o.end <= n, "{o:?}");
                }
                // getorf's circular frames without a stop run three times round
                let span = &three[o.start..o.end];
                let mut got = span.to_vec();
                if o.reverse {
                    seq::revcomp(&mut got);
                }
                assert_eq!(got, o.seq.as_ref(), "{} {o:?}", String::from_utf8_lossy(&s));
            }
        }
    }
}
