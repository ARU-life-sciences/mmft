//! Parallel per-record scans: length, base composition and N runs for
//! every record of a FASTA or FASTQ file using every core ([`records`],
//! re-exported as [`crate::scan`]), and any per-read work on FASTQ in
//! parallel ([`fastq_records`]). Both give the same results, in input
//! order, as reading record by record would, whatever the thread count.
//! For any work on FASTA records on every core, see [`super::pieces`].
//!
//! # How it works
//!
//! The input is cut into chunks at arbitrary byte positions, ignoring
//! records: memory-mapped files in 4 MiB pieces, BGZF by decompressed job
//! (scanned by the thread that inflated it, while it is in cache), streams
//! in 4 MiB reads. Each chunk is summarised on its own (`scan_chunk`): its
//! first partial line, the sequence before its first header, and every
//! record that starts in it. The summaries are then stitched together in
//! order (`Merger`), joining sequences, headers and N runs that cross chunk
//! boundaries. FASTQ is chunked the same way, but its records are parsed
//! whole (see `FqMerger`). Inputs that start with neither `>` nor `@` go
//! through the ordinary reader instead, with the same results.

use super::bgzf;
use super::fasta::{desc_of, id_of, parse_error, trim_cr, Format, ParseErrorKind, Reader, Rest};
use super::input::{self, Compression};
use super::progress::{self, Counter};
use crate::qual::Qual;
use crate::seq::{self, Comp};
use anyhow::{bail, Context, Result};
use memchr::memchr;
use std::fs::File;
use std::io::{self, Read};
use std::ops::Range;
use std::path::Path;

/// What to compute per record (the length always is).
#[derive(Clone, Copy, Debug, Default)]
pub struct Want {
    /// base composition
    pub comp: bool,
    /// runs of N (implies composition, used to skip N-free blocks)
    pub runs: bool,
    /// line layout (for building indexes)
    #[doc(hidden)]
    pub lines: bool,
    /// FASTQ base qualities: [`RecInfo::qual`]
    pub qual: bool,
}

/// One record's summary, for [`records`].
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct RecInfo<'a> {
    /// the header without its `>` or `@`
    pub head: &'a [u8],
    /// bases: the sequence's bytes other than line breaks, spaces and
    /// tabs ([`crate::seq::is_base`]); for FASTQ, the sequence line's
    /// length (less a `\r` ending it), as long as the quality line, as
    /// [`crate::Record::seq_len`] counts it
    pub len: u64,
    /// base composition, if [`Want::comp`] or [`Want::runs`] (else zeros)
    pub comp: &'a Comp,
    /// runs of N/n as 0-based half-open base ranges, in order, if
    /// [`Want::runs`]
    pub runs: &'a [(u64, u64)],
    /// stream offset (uncompressed) of the first sequence byte
    pub offset: u64,
    /// a FASTQ record's quality summary, if [`Want::qual`] (else None, and
    /// always None for FASTA)
    pub qual: Option<Qual>,
    /// the sequence's lines (`Want::lines`)
    #[doc(hidden)]
    pub lines: &'a LineSum,
}

impl<'a> RecInfo<'a> {
    /// Sequence ID: the header up to the first space or tab.
    #[inline]
    pub fn id(&self) -> &'a [u8] {
        id_of(self.head)
    }

    /// Everything after the ID (and its separator), if anything.
    #[inline]
    pub fn desc(&self) -> Option<&'a [u8]> {
        desc_of(self.head)
    }
}

/// The lines of a stretch of sequence, as a mergeable summary: its first
/// line (which may continue an earlier stretch's last), later complete
/// lines as runs of identical (bases, bytes) lines, and the unfinished
/// last line. A record that can be indexed has at most three runs (full
/// lines, one short line, blank lines), so more marks it `bad`. Nor can
/// one with spaces or tabs before a base of a line (`spaced`): a `.fai`
/// would put its bases in the wrong places. At the end of a line they are
/// fine, as `\r` is.
#[doc(hidden)]
#[derive(Default, Debug, Clone, PartialEq, Eq)]
pub struct LineSum {
    pub has_nl: bool,
    /// first line: (bases, bytes including its newline)
    pub head: (u64, u64),
    /// later complete lines: (bases, bytes, how many)
    pub runs: Vec<(u64, u64, u64)>,
    /// bytes after the last newline: (bases, bytes)
    pub frag: (u64, u64),
    pub bad: bool,
    /// a line has a non-base (space, tab, `\r`) before one of its bases
    pub spaced: bool,
    /// the unfinished last line has a non-base, so a base after it on the
    /// same line would make the record `spaced`
    pub frag_space: bool,
}

impl LineSum {
    fn close_line(&mut self, b: u64, w: u64) {
        let line = (self.frag.0 + b, self.frag.1 + w);
        self.frag = (0, 0);
        if !self.has_nl {
            self.has_nl = true;
            self.head = line;
        } else {
            self.push_run(line.0, line.1, 1);
        }
    }

    fn push_run(&mut self, b: u64, w: u64, n: u64) {
        if let Some(r) = self.runs.last_mut() {
            if r.0 == b && r.1 == w {
                r.2 += n;
                return;
            }
        }
        if self.runs.len() == 3 {
            self.bad = true;
        } else {
            self.runs.push((b, w, n));
        }
    }

    /// Appends the summary of the stretch that follows this one.
    fn append(&mut self, o: &LineSum) {
        // o's first bytes continue this stretch's unfinished line
        let first_bases = if o.has_nl { o.head.0 } else { o.frag.0 };
        self.spaced |= o.spaced || (self.frag_space && first_bases > 0);
        if !o.has_nl {
            self.frag.0 += o.frag.0;
            self.frag.1 += o.frag.1;
            self.frag_space |= o.frag_space;
            return;
        }
        self.close_line(o.head.0, o.head.1);
        for &(b, w, n) in &o.runs {
            self.push_run(b, w, n);
        }
        self.frag = o.frag;
        self.frag_space = o.frag_space;
        self.bad |= o.bad;
    }

    /// Notes a piece of a line, `s`, holding `k` non-bases (not `\n`): a
    /// base after a non-base, here or earlier on the line, marks `spaced`.
    /// Only the last `k` bytes are looked at, so this costs nothing for
    /// lines without spaces or `\r`.
    fn piece(&mut self, s: &[u8], k: usize) {
        if self.frag_space && s.len() > k {
            self.spaced = true;
        }
        if k > 0 {
            if s[s.len() - k..].iter().any(|&x| seq::is_base(x)) {
                self.spaced = true;
            }
            self.frag_space = true;
        }
    }

    /// Adds raw bytes `b` (no headers) to the summary.
    fn scan(&mut self, b: &[u8]) {
        let (mut start, mut cr_start) = (0usize, 0usize);
        let cr = seq::line_ends(b, |p, cr_here| {
            let w = p + 1 - start;
            let k = cr_here - cr_start;
            self.piece(&b[start..p], k);
            self.frag_space = false;
            self.close_line((w - 1 - k) as u64, w as u64);
            start = p + 1;
            cr_start = cr_here;
        });
        let w = b.len() - start;
        self.piece(&b[start..], cr - cr_start);
        self.frag.0 += (w - (cr - cr_start)) as u64;
        self.frag.1 += w as u64;
    }
}

/// Summary of a stretch of sequence.
#[derive(Default, Debug)]
struct Seg {
    bases: u64,
    comp: Comp,
    runs: Vec<(u64, u64)>,
    lines: LineSum,
}

/// Bytes handled at a time inside a chunk: the `>` search and the counting
/// both run on it while it is in L1/L2.
const BLOCK: usize = 1 << 16;
pub(super) const CHUNK: usize = 4 << 20;

impl Seg {
    /// Adds raw sequence bytes (line breaks allowed) that follow this segment.
    fn add(&mut self, b: &[u8], want: Want) {
        let Seg {
            bases,
            comp,
            runs,
            lines,
        } = self;
        add_seq(b, want, bases, comp, lines, runs, 0);
    }

    /// Appends segment `o`, which follows this one.
    fn append(&mut self, o: &Seg) {
        for &(s, e) in &o.runs {
            match self.runs.last_mut() {
                Some(l) if s == 0 && l.1 == self.bases => l.1 = self.bases + e,
                _ => self.runs.push((self.bases + s, self.bases + e)),
            }
        }
        self.bases += o.bases;
        self.comp.add(&o.comp);
        self.lines.append(&o.lines);
    }
}

/// Adds raw sequence bytes `b` to a stretch of `bases` bases so far: its
/// composition, lines and N runs (into `runs`, whose own begin at `from`).
fn add_seq(
    b: &[u8],
    want: Want,
    bases: &mut u64,
    comp: &mut Comp,
    lines: &mut LineSum,
    runs: &mut Vec<(u64, u64)>,
    from: usize,
) {
    if want.lines {
        lines.scan(b);
    }
    if !(want.comp || want.runs) {
        *bases += (b.len() - seq::count_non_bases(b)) as u64;
        return;
    }
    for blk in b.chunks(BLOCK) {
        let mut c = Comp::default();
        seq::composition(blk, &mut c);
        if want.runs && c.n > 0 {
            n_runs(blk, *bases, runs, from);
        }
        *bases += blk.len() as u64 - c.nl;
        comp.add(&c);
    }
}

/// Appends the N runs of raw bytes `b`, whose first base is at `pos`; a run
/// touching the previous one (ending at `pos`) extends it, if that one is
/// at index `from` or later (earlier ones belong to another record).
fn n_runs(b: &[u8], mut pos: u64, runs: &mut Vec<(u64, u64)>, from: usize) {
    let mut i = 0;
    while let Some(k) = memchr::memchr2(b'N', b'n', &b[i..]) {
        pos += (k - seq::count_non_bases(&b[i..i + k])) as u64;
        i += k;
        let start = pos;
        while i < b.len() {
            let x = b[i];
            if x | 0x20 == b'n' {
                pos += 1;
            } else if seq::is_base(x) {
                break;
            }
            i += 1;
        }
        let mine = runs.len() > from;
        match runs.last_mut() {
            Some(l) if mine && l.1 == start => l.1 = pos,
            _ => runs.push((start, pos)),
        }
    }
}

/// A record starting in a chunk. Nothing in it is allocated per record:
/// the header is a range of the chunk, and the N runs are in the chunk's
/// `runs`, from `runs_from` to the next part's (so a chunk of many short
/// records costs no allocations, nor frees on the merging thread).
struct Part {
    /// the header, in the chunk (without a trailing `\r` if it ended)
    head: Range<usize>,
    /// the header line continues into the next chunk
    open: bool,
    /// where the sequence starts in the chunk (if the header ended in it)
    seq_start: usize,
    bases: u64,
    comp: Comp,
    lines: LineSum,
    runs_from: usize,
}

/// Summary of one chunk.
#[derive(Default)]
struct ChunkSum {
    /// the chunk begins with a header (it was taken to start a line)
    head_first: bool,
    /// bytes of the first, partial line (if not a header): a header's tail
    /// or sequence, which only the merge can tell
    prefix_len: usize,
    prefix: Seg,
    /// sequence after that line, before the first header in the chunk
    lead: Seg,
    parts: Vec<Part>,
    /// the parts' N runs
    runs: Vec<(u64, u64)>,
}

/// Summarises chunk `d`. `at_line_start`: whether d[0] starts a line (for
/// BGZF jobs this is assumed, and checked by the merge).
fn scan_chunk(d: &[u8], at_line_start: bool, want: Want) -> ChunkSum {
    let mut cs = ChunkSum::default();
    let mut i = 0;
    if at_line_start && d.first() == Some(&b'>') {
        cs.head_first = true;
    } else {
        let pend = memchr(b'\n', d).map_or(d.len(), |k| k + 1);
        cs.prefix_len = pend;
        cs.prefix.add(&d[..pend], want);
        i = pend;
    }
    // i is at a line start (or the end)
    while i < d.len() {
        if d[i] == b'>' && (i > 0 || at_line_start) {
            let (hend, open) = match memchr(b'\n', &d[i + 1..]) {
                Some(k) => (i + 1 + k, false),
                None => (d.len(), true),
            };
            let mut he = hend;
            if !open && he > i + 1 && d[he - 1] == b'\r' {
                he -= 1;
            }
            cs.parts.push(Part {
                head: i + 1..he,
                open,
                seq_start: hend + 1,
                bases: 0,
                comp: Comp::default(),
                lines: LineSum::default(),
                runs_from: cs.runs.len(),
            });
            i = if open { d.len() } else { hend + 1 };
            continue;
        }
        // sequence up to the next header, a block at a time
        let wend = (i + BLOCK).min(d.len());
        let mut from = i;
        let mut stop = wend;
        while let Some(k) = memchr(b'>', &d[from..wend]) {
            let p = from + k;
            if p > 0 && d[p - 1] == b'\n' {
                stop = p;
                break;
            }
            from = p + 1;
        }
        let b = &d[i..stop];
        match cs.parts.last_mut() {
            Some(p) => add_seq(
                b,
                want,
                &mut p.bases,
                &mut p.comp,
                &mut p.lines,
                &mut cs.runs,
                p.runs_from,
            ),
            None => cs.lead.add(b, want),
        }
        i = stop;
    }
    cs
}

/// Not FASTA or FASTQ from its first byte: use the ordinary reader instead.
#[derive(Debug)]
struct Fallback;

impl std::fmt::Display for Fallback {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str("input needs the sequential reader")
    }
}

impl std::error::Error for Fallback {}

/// One format's chunked scan: `scan` summarises a chunk on a worker (`ls`:
/// whether the chunk is known to start a line), and `push` takes the
/// summaries in stream order, with their chunks.
trait Scan {
    type Sum: Send;
    /// What to take `ls` to be for BGZF jobs, whose first byte may or may
    /// not start a line.
    const ASSUME_LS: bool;
    fn scan(want: Want, d: &[u8], ls: bool) -> Self::Sum;
    fn push(&mut self, s: Self::Sum, d: &[u8]) -> Result<()>;
    /// After the last chunk.
    fn finish(&mut self) -> Result<()>;
}

struct Acc {
    head: Vec<u8>,
    open: bool,
    offset: u64,
    seg: Seg,
}

/// Stitches FASTA chunk summaries together, in order, into records.
struct Merger<F> {
    want: Want,
    /// the record still open at the end of the last chunk (its buffers are
    /// reused from record to record)
    cur: Acc,
    live: bool,
    /// last byte of the previous chunk
    prev: u8,
    first: bool,
    /// stream offset of the next chunk
    off: u64,
    f: F,
}

impl<F: FnMut(&RecInfo) -> Result<()>> Merger<F> {
    fn new(want: Want, f: F) -> Self {
        Merger {
            want,
            cur: Acc {
                head: Vec::new(),
                open: false,
                offset: 0,
                seg: Seg::default(),
            },
            live: false,
            prev: b'\n',
            first: true,
            off: 0,
            f,
        }
    }

    fn emit(&mut self) -> Result<()> {
        if self.live {
            self.live = false;
            let a = &self.cur;
            (self.f)(&RecInfo {
                head: &a.head,
                len: a.seg.bases,
                comp: &a.seg.comp,
                runs: &a.seg.runs,
                offset: a.offset,
                qual: None,
                lines: &a.seg.lines,
            })?;
        }
        Ok(())
    }
}

impl<F: FnMut(&RecInfo) -> Result<()>> Scan for Merger<F> {
    type Sum = ChunkSum;
    const ASSUME_LS: bool = true;

    fn scan(want: Want, d: &[u8], ls: bool) -> ChunkSum {
        scan_chunk(d, ls, want)
    }

    fn push(&mut self, mut cs: ChunkSum, d: &[u8]) -> Result<()> {
        if d.is_empty() {
            return Ok(());
        }
        if self.first {
            self.first = false;
            if !cs.head_first {
                return Err(Fallback.into());
            }
        } else if cs.head_first && self.prev != b'\n' {
            // the chunk was assumed to start a line, but doesn't
            cs = scan_chunk(d, false, self.want);
        }
        self.prev = d[d.len() - 1];
        let off = self.off;
        self.off += d.len() as u64;
        if !cs.head_first {
            if !self.live {
                bail!("internal error: sequence before the first record");
            }
            let acc = &mut self.cur;
            if acc.open {
                let pre = &d[..cs.prefix_len];
                match pre.strip_suffix(b"\n") {
                    Some(h) => {
                        acc.head.extend_from_slice(h);
                        if acc.head.last() == Some(&b'\r') {
                            acc.head.pop();
                        }
                        acc.open = false;
                        acc.offset = off + cs.prefix_len as u64;
                    }
                    None => acc.head.extend_from_slice(pre),
                }
            } else {
                acc.seg.append(&cs.prefix);
            }
            acc.seg.append(&cs.lead);
        }
        let ChunkSum { parts, runs, .. } = cs;
        let mut parts = parts.into_iter().peekable();
        while let Some(p) = parts.next() {
            self.emit()?;
            let offset = off + p.seq_start as u64;
            // its runs end where the next part's begin
            let Some(next) = parts.peek() else {
                let a = &mut self.cur;
                a.head.clear();
                a.head.extend_from_slice(&d[p.head]);
                a.open = p.open;
                a.offset = offset;
                a.seg.bases = p.bases;
                a.seg.comp = p.comp;
                a.seg.lines = p.lines;
                a.seg.runs.clear();
                a.seg.runs.extend_from_slice(&runs[p.runs_from..]);
                self.live = true;
                break;
            };
            // whole in this chunk (only the last part can be open)
            (self.f)(&RecInfo {
                head: &d[p.head.clone()],
                len: p.bases,
                comp: &p.comp,
                runs: &runs[p.runs_from..next.runs_from],
                offset,
                qual: None,
                lines: &p.lines,
            })?;
        }
        Ok(())
    }

    fn finish(&mut self) -> Result<()> {
        self.emit()
    }
}

// FASTQ. A record can't be found from an arbitrary byte, as a quality line
// may start with '@'. So each chunk's worker guesses where its first record
// starts (an '@' line two lines before a '+' line) and parses the records
// from there; the merge checks the guess by parsing, in order, the bytes
// before it (the previous chunk's unfinished record and this chunk's start),
// and parses the chunk itself if the guess was wrong. Results never depend
// on the guess, only speed does. Records are read as the sequential reader
// reads them (4-line FASTQ, blank lines allowed between records).

/// What stopped a FASTQ parse.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum FqStop {
    /// every byte used
    Done,
    /// a record runs past the end
    More,
    /// malformed input, at a byte
    Bad(FqBad, usize),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum FqBad {
    /// a record starts with this byte, not '@'
    Start(u8),
    NoPlus,
    Truncated,
    NoQual,
    Lengths,
}

fn fq_error(bad: FqBad, at: u64) -> anyhow::Error {
    let kind = match bad {
        FqBad::Start(found) => ParseErrorKind::InvalidStart {
            expected: b'@',
            found,
        },
        FqBad::NoPlus => ParseErrorKind::NoSeparator,
        FqBad::Truncated | FqBad::NoQual => ParseErrorKind::Truncated,
        FqBad::Lengths => ParseErrorKind::UnequalLengths,
    };
    parse_error(kind, at)
}

/// Parses whole FASTQ records from the start of `b`, which is at a record
/// start (or blank lines before one), calling `rec(header, sequence line,
/// quality line)` (ranges in `b`) for each. Returns the bytes used and why
/// it stopped; with `eof` a record cut short by the end is malformed, not
/// `More`.
fn fq_parse<E>(
    b: &[u8],
    eof: bool,
    mut rec: impl FnMut(Range<usize>, Range<usize>, Range<usize>) -> Result<(), E>,
) -> Result<(usize, FqStop), E> {
    let nl = |from: usize| memchr(b'\n', &b[from..]).map(|k| from + k);
    let mut i = 0;
    loop {
        while i < b.len() && matches!(b[i], b'\n' | b'\r' | b' ' | b'\t') {
            i += 1;
        }
        if i == b.len() {
            return Ok((i, FqStop::Done));
        }
        let r = i;
        let short = |bad| {
            (
                r,
                if eof {
                    FqStop::Bad(bad, r)
                } else {
                    FqStop::More
                },
            )
        };
        if b[r] != b'@' {
            return Ok((r, FqStop::Bad(FqBad::Start(b[r]), r)));
        }
        let Some(h) = nl(r + 1) else {
            return Ok(short(FqBad::Truncated));
        };
        let Some(s) = nl(h + 1) else {
            return Ok(short(FqBad::Truncated));
        };
        match b.get(s + 1) {
            None => return Ok(short(FqBad::Truncated)),
            Some(b'+') => {}
            Some(_) => return Ok((r, FqStop::Bad(FqBad::NoPlus, r))),
        }
        let Some(p) = nl(s + 1) else {
            return Ok(short(FqBad::NoQual));
        };
        let (q, next) = match nl(p + 1) {
            Some(q) => (q, q + 1),
            None if eof => (b.len(), b.len()),
            None => return Ok((r, FqStop::More)),
        };
        // as the reader: a line is its bytes less a `\r` ending it
        if trim_cr(&b[h + 1..s]).len() != trim_cr(&b[p + 1..q]).len() {
            return Ok((r, FqStop::Bad(FqBad::Lengths, r)));
        }
        let he = if h > r + 1 && b[h - 1] == b'\r' {
            h - 1
        } else {
            h
        };
        rec(r + 1..he, h + 1..s, p + 1..q)?;
        i = next;
    }
}

/// The quality summary of a quality line (without a trailing `\r`).
fn qual_of(q: &[u8]) -> Qual {
    Qual::of(q.strip_suffix(b"\r").unwrap_or(q))
}

/// Where the first record starting in chunk `d` probably is: an '@' at a
/// line start whose line + 2 starts with '+'. None if no such line can be
/// checked inside the chunk.
fn fq_guess(d: &[u8], ls: bool) -> Option<usize> {
    let nl = |from: usize| memchr(b'\n', &d[from..]).map(|k| from + k);
    let next = |from: usize| memchr::memmem::find(&d[from..], b"\n@").map(|k| from + k + 1);
    let mut p = if ls && d.first() == Some(&b'@') {
        0
    } else {
        next(0)?
    };
    loop {
        let s = nl(nl(p)? + 1)?;
        match d.get(s + 1)? {
            b'+' => return Some(p),
            _ => p = next(p)?,
        }
    }
}

/// A record parsed by a worker.
struct FqPart {
    /// in `FqSum::heads`
    head: Range<usize>,
    /// first sequence byte, in the chunk
    seq: usize,
    /// the sequence line's length, less a `\r` ending it
    len: u64,
    seg: Seg,
}

/// Summary of a FASTQ chunk: the records from the guessed first record
/// start up to the first that runs past the chunk (or is malformed).
#[derive(Default)]
struct FqSum {
    guess: Option<usize>,
    /// end of the parsed records
    end: usize,
    heads: Vec<u8>,
    recs: Vec<FqPart>,
    /// the records' quality summaries, in step with `recs`, if wanted
    /// (kept apart so scans that don't want them carry nothing extra)
    quals: Vec<Qual>,
}

fn fq_chunk(d: &[u8], ls: bool, want: Want) -> FqSum {
    let mut c = FqSum::default();
    let Some(k) = fq_guess(d, ls) else {
        return c;
    };
    let (heads, recs, quals) = (&mut c.heads, &mut c.recs, &mut c.quals);
    let (used, _) = fq_parse::<std::convert::Infallible>(&d[k..], false, |h, s, q| {
        let mut seg = Seg::default();
        seg.add(&d[k + s.start..k + s.end], want);
        let at = heads.len();
        heads.extend_from_slice(&d[k + h.start..k + h.end]);
        recs.push(FqPart {
            head: at..heads.len(),
            seq: k + s.start,
            len: trim_cr(&d[k + s.start..k + s.end]).len() as u64,
            seg,
        });
        if want.qual {
            quals.push(qual_of(&d[k + q.start..k + q.end]));
        }
        Ok(())
    })
    .unwrap_or_else(|e| match e {});
    c.guess = Some(k);
    c.end = k + used;
    c
}

/// Stitches FASTQ chunk summaries together, in order.
struct FqMerger<F> {
    want: Want,
    /// bytes not yet parsed, from a record start
    carry: Vec<u8>,
    /// stream offset of carry[0]
    off: u64,
    f: F,
}

impl<F: FnMut(&RecInfo) -> Result<()>> FqMerger<F> {
    fn new(want: Want, f: F) -> Self {
        FqMerger {
            want,
            carry: Vec::new(),
            off: 0,
            f,
        }
    }

    /// Passes on the whole records at the start of `carry` and drops them.
    fn drain(&mut self, eof: bool) -> Result<()> {
        let (want, off, carry, f) = (self.want, self.off, &self.carry, &mut self.f);
        let (used, stop) = fq_parse(carry, eof, |h, s, q| {
            let mut seg = Seg::default();
            seg.add(&carry[s.clone()], want);
            f(&RecInfo {
                head: &carry[h],
                len: trim_cr(&carry[s.clone()]).len() as u64,
                comp: &seg.comp,
                runs: &seg.runs,
                offset: off + s.start as u64,
                qual: want.qual.then(|| qual_of(&carry[q])),
                lines: &seg.lines,
            })
        })?;
        if let FqStop::Bad(bad, at) = stop {
            return Err(fq_error(bad, off + at as u64));
        }
        self.carry.drain(..used);
        self.off += used as u64;
        Ok(())
    }
}

impl<F: FnMut(&RecInfo) -> Result<()>> Scan for FqMerger<F> {
    type Sum = FqSum;
    const ASSUME_LS: bool = false;

    fn scan(want: Want, d: &[u8], ls: bool) -> FqSum {
        fq_chunk(d, ls, want)
    }

    fn push(&mut self, c: FqSum, d: &[u8]) -> Result<()> {
        let d_off = self.off + self.carry.len() as u64;
        let k = c.guess.unwrap_or(d.len());
        // the bytes before the guess must be whole records
        self.carry.extend_from_slice(&d[..k]);
        self.drain(false)?;
        if c.guess.is_some() && self.carry.is_empty() {
            for (i, r) in c.recs.iter().enumerate() {
                (self.f)(&RecInfo {
                    head: &c.heads[r.head.clone()],
                    len: r.len,
                    comp: &r.seg.comp,
                    runs: &r.seg.runs,
                    offset: d_off + r.seq as u64,
                    qual: c.quals.get(i).copied(),
                    lines: &r.seg.lines,
                })?;
            }
            self.carry.extend_from_slice(&d[c.end..]);
            self.off = d_off + c.end as u64;
            return Ok(());
        }
        // a wrong guess, or none: parse the chunk here
        self.carry.extend_from_slice(&d[k..]);
        self.drain(false)
    }

    fn finish(&mut self) -> Result<()> {
        self.drain(true)
    }
}

/// A FASTQ record, for [`fastq_records`].
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct FqRec<'a> {
    /// the header without its `@`
    pub head: &'a [u8],
    /// the sequence line
    pub seq: &'a [u8],
    /// the quality line, as long as `seq`
    pub qual: &'a [u8],
}

impl<'a> FqRec<'a> {
    /// Read ID: the header up to the first space or tab.
    #[inline]
    pub fn id(&self) -> &'a [u8] {
        id_of(self.head)
    }

    /// Everything after the ID (and its separator), if anything.
    #[inline]
    pub fn desc(&self) -> Option<&'a [u8]> {
        desc_of(self.head)
    }
}

fn fq_rec<'a>(b: &'a [u8], h: Range<usize>, s: Range<usize>, q: Range<usize>) -> FqRec<'a> {
    let cr = |x: &'a [u8]| x.strip_suffix(b"\r").unwrap_or(x);
    FqRec {
        head: &b[h],
        seq: cr(&b[s]),
        qual: cr(&b[q]),
    }
}

/// Stops `fastq_records` early.
#[derive(Debug)]
pub(super) struct Stopped;

impl std::fmt::Display for Stopped {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str("stopped")
    }
}

impl std::error::Error for Stopped {}

/// Runs `work` on every record of a FASTQ reader in parallel chunks of the
/// input, found as the parallel scan finds them: each worker adds a
/// record's output to its chunk's `O` (made by `make`; worker state from
/// `init`), and `emit` gets the chunks' outputs in input order, returning
/// false to stop reading. A chunk whose guessed first record was wrong is
/// worked on by the calling thread instead, so results never depend on how
/// the input was cut. Reads the rest of `r`, which must be FASTQ (or empty);
/// a malformed record is an error giving its byte offset. A BGZF file
/// opened by path (as [`crate::open`] does) is inflated by the workers
/// themselves, each parsing what it inflated.
///
/// Here, the IDs of reads with a mean quality of at least 30, with a
/// reused buffer as each worker's state:
///
/// ```
/// let fq = b"@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\n####\n@r3\nGG\n+\n??\n".to_vec();
/// let mut r = mmft::Reader::new(std::io::Cursor::new(fq));
/// let mut good = Vec::new();
/// mmft::fastq_records(
///     &mut r,
///     4,
///     Vec::<u32>::new,          // each worker's state: a scratch buffer
///     Vec::new,                 // one chunk's output
///     |scores, ids: &mut Vec<Vec<u8>>, rec| {
///         scores.clear();
///         scores.extend(rec.qual.iter().map(|&q| (q - 33) as u32));
///         if scores.iter().sum::<u32>() >= 30 * scores.len() as u32 {
///             ids.push(rec.id().to_vec());
///         }
///     },
///     |ids| {
///         good.extend(ids);
///         Ok(true) // false stops reading
///     },
/// )?;
/// assert_eq!(good, [b"r1".to_vec(), b"r3".to_vec()]);
/// # Ok::<(), anyhow::Error>(())
/// ```
pub fn fastq_records<S, O, N, M, W, E>(
    r: &mut Reader,
    threads: usize,
    init: N,
    make: M,
    work: W,
    emit: E,
) -> Result<()>
where
    O: Send,
    N: Fn() -> S + Sync,
    M: Fn() -> O + Sync,
    W: Fn(&mut S, &mut O, &FqRec) + Sync,
    E: FnMut(O) -> Result<bool>,
{
    let threads = crate::util::threads_or_default(threads);
    match r.peek_format()? {
        None => return Ok(()),
        Some(Format::Fasta) => bail!("fastq_records needs FASTQ input"),
        Some(Format::Fastq) => {}
    }
    let progress = r.progress();
    let (rest, base) = r.take_rest();
    fastq_records_in(rest, base, progress, threads, CHUNK, init, make, work, emit)
}

/// `fastq_records` with chunks of `size` bytes.
#[allow(clippy::too_many_arguments)]
fn fastq_records_in<S, O, N, M, W, E>(
    rest: Rest,
    base: u64,
    progress: Option<Counter>,
    threads: usize,
    size: usize,
    init: N,
    make: M,
    work: W,
    mut emit: E,
) -> Result<()>
where
    O: Send,
    N: Fn() -> S + Sync,
    M: Fn() -> O + Sync,
    W: Fn(&mut S, &mut O, &FqRec) + Sync,
    E: FnMut(O) -> Result<bool>,
{
    struct Chunk<O> {
        guess: Option<usize>,
        end: usize,
        out: O,
    }
    let chunk = |st: &mut S, d: &[u8], ls: bool| -> Chunk<O> {
        let mut out = make();
        let Some(k) = fq_guess(d, ls) else {
            return Chunk {
                guess: None,
                end: 0,
                out,
            };
        };
        let b = &d[k..];
        let (used, _) = fq_parse::<std::convert::Infallible>(b, false, |h, s, q| {
            work(st, &mut out, &fq_rec(b, h, s, q));
            Ok(())
        })
        .unwrap_or_else(|e| match e {});
        Chunk {
            guess: Some(k),
            end: k + used,
            out,
        }
    };
    // bytes not yet parsed (from a record start) and their stream offset
    let (mut carry, mut off) = (Vec::new(), base);
    let mut st = init();
    // works on the whole records at the start of `carry` here, drops them
    let drain =
        |carry: &mut Vec<u8>, off: &mut u64, st: &mut S, emit: &mut E, eof: bool| -> Result<()> {
            let mut out = make();
            let (used, stop) = fq_parse::<std::convert::Infallible>(carry, eof, |h, s, q| {
                work(st, &mut out, &fq_rec(carry, h, s, q));
                Ok(())
            })
            .unwrap_or_else(|e| match e {});
            let go = emit(out)?;
            if let FqStop::Bad(bad, at) = stop {
                return Err(fq_error(bad, *off + at as u64));
            }
            carry.drain(..used);
            *off += used as u64;
            if !go {
                return Err(Stopped.into());
            }
            Ok(())
        };
    let mut consume = |c: Chunk<O>, d: &[u8]| -> Result<()> {
        let d_off = off + carry.len() as u64;
        let k = c.guess.unwrap_or(d.len());
        // the bytes before the guess must be whole records
        carry.extend_from_slice(&d[..k]);
        drain(&mut carry, &mut off, &mut st, &mut emit, false)?;
        if c.guess.is_some() && carry.is_empty() {
            let go = emit(c.out)?;
            carry.extend_from_slice(&d[c.end..]);
            off = d_off + c.end as u64;
            return if go { Ok(()) } else { Err(Stopped.into()) };
        }
        // a wrong guess, or none: work on the chunk here
        carry.extend_from_slice(&d[k..]);
        drain(&mut carry, &mut off, &mut st, &mut emit, false)
    };
    let r = match rest {
        Rest::Mapped(map, from) => mapped(
            &map,
            from,
            threads,
            size,
            progress.as_ref(),
            &init,
            chunk,
            consume,
        ),
        Rest::Stream(first, src) => streamed(first, src, threads, size, &init, chunk, consume),
        Rest::Bgzf(path) if threads <= 1 => {
            // one thread: inflating on a helper thread overlaps better
            let (mut src, _) = input::open_with(&path, 1, progress)?;
            io::copy(&mut (&mut src).take(base), &mut io::sink())?;
            streamed(Vec::new(), Some(src), threads, size, &init, chunk, consume)
        }
        Rest::Bgzf(path) => {
            // inflated and parsed by the same worker, a job at a time; the
            // reader had read up to `base`, which is where records resume
            let file =
                File::open(&path).with_context(|| format!("cannot open {}", path.display()))?;
            let mut at = 0u64;
            bgzf::par_map(
                progress::counted(Box::new(file), progress.as_ref(), 0),
                threads,
                &init,
                |st, d| chunk(st, d, false),
                |d, c| {
                    let s = at;
                    at += d.len() as u64;
                    if at <= base {
                        return Ok(());
                    }
                    if s < base {
                        let none = Chunk {
                            guess: None,
                            end: 0,
                            out: make(),
                        };
                        return consume(none, &d[(base - s) as usize..]);
                    }
                    consume(c, d)
                },
            )
        }
    };
    match r {
        Err(e) if e.is::<Stopped>() => Ok(()),
        Err(e) => Err(e),
        Ok(()) => match drain(&mut carry, &mut off, &mut st, &mut emit, true) {
            Err(e) if e.is::<Stopped>() => Ok(()),
            r => r,
        },
    }
}

/// Runs `map` on every read of FASTQ reader `r` on `threads` threads, and
/// hands the results to `each` on the calling thread, in input order: the
/// simple form of [`fastq_records`], which adds per-thread state, a chunk's
/// output and stopping early. An error from `each` stops it.
///
/// ```
/// let fq = b"@r1\nACGT\n+\nIIII\n@r2\nACGTACGT\n+\nII#IIIII\n".to_vec();
/// let mut r = mmft::Reader::new(std::io::Cursor::new(fq));
/// let mut n = (0, 0);
/// mmft::fastq_map(
///     &mut r,
///     8,
///     |rec| (rec.seq.len(), rec.qual.iter().all(|&q| q >= b'5')), // in parallel
///     |(len, good)| {                                             // in order
///         n.0 += len;
///         n.1 += good as usize;
///         Ok(())
///     },
/// )?;
/// assert_eq!(n, (12, 1));
/// # Ok::<(), anyhow::Error>(())
/// ```
pub fn fastq_map<T, M, E>(r: &mut Reader, threads: usize, map: M, mut each: E) -> Result<()>
where
    T: Send,
    M: Fn(&FqRec) -> T + Sync,
    E: FnMut(T) -> Result<()>,
{
    let threads = crate::util::threads_or_default(threads);
    fastq_records(
        r,
        threads,
        || (),
        Vec::new,
        |_, out: &mut Vec<T>, rec| out.push(map(rec)),
        |out| {
            for t in out {
                each(t)?;
            }
            Ok(true)
        },
    )
}

/// Calls `f` for every record of `path` (`-` = stdin), in order,
/// scanning on `threads` cores (0 for [`crate::default_threads`]) where
/// the input allows it: memory-mapped files, BGZF, gzip files and streams
/// of FASTA or FASTQ (gzip from stdin and zstd are inflated on one thread,
/// so that limits it). Re-exported as [`crate::scan`].
///
/// An error from `f` stops the scan and is returned.
///
/// ```
/// # let dir = std::env::temp_dir().join(format!("mmft-doc-scan-{}", std::process::id()));
/// # std::fs::create_dir_all(&dir)?;
/// let fa = dir.join("g.fa");
/// std::fs::write(&fa, ">chr1 x\nACGTNNNNAC\nGG\n>chr2\nnnTT\n")?;
///
/// let want = mmft::Want { comp: true, runs: true, ..Default::default() };
/// let mut rows = Vec::new();
/// mmft::scan(&fa, 4, want, |r| {
///     rows.push((r.id().to_vec(), r.len, r.comp.gc(), r.runs.to_vec()));
///     Ok(())
/// })?;
/// assert_eq!(rows, [
///     (b"chr1".to_vec(), 12, 5, vec![(4, 8)]),
///     (b"chr2".to_vec(), 4, 0, vec![(0, 2)]),
/// ]);
/// # std::fs::remove_dir_all(&dir)?;
/// # Ok::<(), anyhow::Error>(())
/// ```
pub fn records<F>(path: impl AsRef<Path>, threads: usize, want: Want, f: F) -> Result<()>
where
    F: FnMut(&RecInfo) -> Result<()>,
{
    let path = path.as_ref();
    let progress = progress::for_path(crate::util::not_dash(path));
    records_with(path, threads, want, progress, f)
}

/// [`records`], counting the file's bytes into `progress` as they are read.
pub(crate) fn records_with<F>(
    path: &Path,
    threads: usize,
    want: Want,
    progress: Option<Counter>,
    f: F,
) -> Result<()>
where
    F: FnMut(&RecInfo) -> Result<()>,
{
    let path = crate::util::not_dash(path);
    let threads = crate::util::threads_or_default(threads);
    let mut f = f;
    match parallel(path, threads, want, progress.as_ref(), &mut f) {
        Err(e) if e.is::<Fallback>() => {}
        r => return r,
    }
    sequential(
        input::open_reader_with(crate::util::dash(path), threads, progress)?,
        want,
        f,
    )
}

/// The ordinary reader (odd starts, GenBank/EMBL).
fn sequential<F>(mut r: Reader, want: Want, mut f: F) -> Result<()>
where
    F: FnMut(&RecInfo) -> Result<()>,
{
    if want.qual && r.peek_format()? == Some(Format::Fastq) {
        // whole records, for their qualities
        while let Some(sp) = r.next_span()? {
            let rec = r.record(&sp);
            let mut seg = Seg::default();
            seg.add(rec.raw, want);
            f(&RecInfo {
                head: rec.head,
                len: rec.seq_len() as u64,
                comp: &seg.comp,
                runs: &seg.runs,
                offset: r.seq_offset(),
                qual: rec.qual.map(Qual::of),
                lines: &seg.lines,
            })?;
        }
        return Ok(());
    }
    let mut head = Vec::new();
    while let Some(fmt) = r.next_header(&mut head)? {
        let mut seg = Seg::default();
        // a FASTQ sequence line's bytes, less a `\r` ending it
        let (mut n, mut last) = (0u64, None);
        r.stream_seq(fmt, |c| {
            seg.add(c, want);
            n += c.len() as u64;
            last = c.last().copied().or(last);
            Ok(())
        })?;
        let len = match fmt {
            Format::Fasta => seg.bases,
            Format::Fastq => n - (last == Some(b'\r')) as u64,
        };
        f(&RecInfo {
            head: &head,
            len,
            comp: &seg.comp,
            runs: &seg.runs,
            offset: r.seq_offset(),
            qual: None,
            lines: &seg.lines,
        })?;
    }
    Ok(())
}

/// Where a parallel scan reads from.
enum Source<'a> {
    Map(&'a memmap2::Mmap),
    Bgzf(Box<dyn Read + Send>),
    /// a stream, with its first chunk already read
    Stream(Vec<u8>, Box<dyn Read + Send>),
}

fn parallel<F>(
    path: Option<&Path>,
    threads: usize,
    want: Want,
    progress: Option<&Counter>,
    f: F,
) -> Result<()>
where
    F: FnMut(&RecInfo) -> Result<()>,
{
    if let Some(p) = path.filter(|p| p.as_os_str() != "-") {
        let file = File::open(p).with_context(|| format!("cannot open {}", p.display()))?;
        match input::file_compression(p)? {
            Compression::Plain if file.metadata()?.is_file() => {
                // Safety: read-only map; as elsewhere, the file is assumed
                // not to be truncated while it is read.
                if let Ok(map) = unsafe { memmap2::Mmap::map(&file) } {
                    let first = map.first().copied();
                    return by_format(Source::Map(&map), first, threads, want, progress, f);
                }
            }
            // (one thread does better streaming, with inflation on a helper)
            Compression::Bgzf if threads > 1 => {
                // the first byte tells the format (read as the scan will
                // read it, so a broken file gives the same error)
                let mut b = [0u8];
                let n = bgzf::ParReader::new(Box::new(File::open(p)?), 1).read(&mut b)?;
                let first = (n == 1).then_some(b[0]);
                let file = progress::counted(Box::new(file), progress, 0);
                return by_format(Source::Bgzf(file), first, threads, want, progress, f);
            }
            _ => {}
        }
    }
    // a stream: read the first chunk here, to fall back before starting
    let (mut src, _) = input::open_with(crate::util::dash(path), threads, progress.cloned())?;
    let mut first = Vec::new();
    read_chunk(&mut src, &mut first, CHUNK)?;
    let b = first.first().copied();
    if !matches!(b, Some(b'>' | b'@')) {
        let r = Reader::new(io::Cursor::new(first).chain(src));
        return sequential(r, want, f);
    }
    by_format(Source::Stream(first, src), b, threads, want, progress, f)
}

/// Scans FASTA or FASTQ, from the first byte of the input.
fn by_format<F>(
    src: Source,
    first: Option<u8>,
    threads: usize,
    want: Want,
    progress: Option<&Counter>,
    f: F,
) -> Result<()>
where
    F: FnMut(&RecInfo) -> Result<()>,
{
    match first {
        Some(b'>') => run(src, threads, want, progress, Merger::new(want, f)),
        Some(b'@') => run(src, threads, want, progress, FqMerger::new(want, f)),
        _ => Err(Fallback.into()),
    }
}

fn run<M: Scan>(
    src: Source,
    threads: usize,
    want: Want,
    progress: Option<&Counter>,
    mut m: M,
) -> Result<()> {
    match src {
        Source::Map(map) => mapped(
            map,
            0,
            threads,
            CHUNK,
            progress,
            || (),
            |_, d, ls| M::scan(want, d, ls),
            |s, d| m.push(s, d),
        )?,
        Source::Bgzf(file) => bgzf::par_map(
            file,
            threads,
            || (),
            |_, d| M::scan(want, d, M::ASSUME_LS),
            |d, s| m.push(s, d),
        )?,
        Source::Stream(first, src) => streamed(
            first,
            Some(src),
            threads,
            CHUNK,
            || (),
            |_, d, ls| M::scan(want, d, ls),
            |s, d| m.push(s, d),
        )?,
    }
    m.finish()
}

/// A stream in CHUNK reads (`first` already made, then `src`): `work`
/// summarises each chunk on a worker (`ls`: whether it starts a line), and
/// `consume` takes the summaries in order, with their chunks.
pub(super) fn streamed<S, O, N, W, C>(
    first: Vec<u8>,
    mut src: Option<Box<dyn Read + Send>>,
    threads: usize,
    size: usize,
    init: N,
    work: W,
    mut consume: C,
) -> Result<()>
where
    O: Send,
    N: Fn() -> S + Sync,
    W: Fn(&mut S, &[u8], bool) -> O + Sync,
    C: FnMut(O, &[u8]) -> Result<()>,
{
    let mut pending = Some(first);
    let mut prev = b'\n';
    // chunk buffers go back to the producer once merged
    let pool: std::sync::Mutex<Vec<Vec<u8>>> = Default::default();
    let pool = &pool;
    crate::par::ordered(
        threads,
        move || -> Result<Option<(Vec<u8>, bool)>> {
            let d = match (pending.take(), &mut src) {
                (Some(d), _) if !d.is_empty() => d,
                (_, Some(src)) => {
                    let mut d = pool.lock().unwrap().pop().unwrap_or_default();
                    read_chunk(src, &mut d, size)?;
                    d
                }
                (_, None) => return Ok(None),
            };
            if d.is_empty() {
                return Ok(None);
            }
            let ls = prev == b'\n';
            prev = d[d.len() - 1];
            Ok(Some((d, ls)))
        },
        init,
        |st, (d, ls)| {
            let cs = work(st, &d, ls);
            (d, cs)
        },
        |(d, cs)| {
            consume(cs, &d)?;
            pool.lock().unwrap().push(d);
            Ok(())
        },
    )
}

/// Replaces `v` with up to `size` bytes (fewer only at the end).
fn read_chunk(r: &mut dyn Read, v: &mut Vec<u8>, size: usize) -> io::Result<()> {
    v.clear();
    r.take(size as u64).read_to_end(v)?;
    Ok(())
}

/// A memory-mapped plain file from byte `from`, in CHUNK pieces, as for
/// `streamed`. Pages are handed back to the kernel once scanned, so memory
/// stays small.
#[allow(clippy::too_many_arguments)]
pub(super) fn mapped<S, O, N, W, C>(
    map: &memmap2::Mmap,
    from: usize,
    threads: usize,
    size: usize,
    progress: Option<&Counter>,
    init: N,
    work: W,
    mut consume: C,
) -> Result<()>
where
    O: Send,
    N: Fn() -> S + Sync,
    W: Fn(&mut S, &[u8], bool) -> O + Sync,
    C: FnMut(O, &[u8]) -> Result<()>,
{
    #[cfg(unix)]
    let _ = map.advise(memmap2::Advice::Sequential);
    let n = map.len();
    let mut s = from;
    crate::par::ordered(
        threads,
        move || -> Result<Option<(usize, usize)>> {
            let r = (s < n).then(|| (s, (s + size).min(n)));
            s += size;
            Ok(r)
        },
        init,
        |st, (s, e)| {
            let ls = s == from || map[s - 1] == b'\n';
            let cs = work(st, &map[s..e], ls);
            #[cfg(unix)]
            // Safety: read-only file-backed map; dropped pages are re-read
            // from the page cache if touched again (by the merge).
            unsafe {
                let _ = map.unchecked_advise_range(memmap2::UncheckedAdvice::DontNeed, s, e - s);
            }
            (s, e, cs)
        },
        |(s, e, cs)| {
            consume(cs, &map[s..e])?;
            if let Some(c) = progress {
                c.reach(e as u64);
            }
            Ok(())
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    type Rec = (
        Vec<u8>,
        u64,
        Comp,
        Vec<(u64, u64)>,
        u64,
        LineSum,
        Option<Qual>,
    );

    fn serial(data: &[u8], want: Want) -> Vec<Rec> {
        let mut v = vec![];
        let r = Reader::new(io::Cursor::new(data.to_vec()));
        sequential(r, want, |r| {
            v.push((
                r.head.to_vec(),
                r.len,
                *r.comp,
                r.runs.to_vec(),
                r.offset,
                r.lines.clone(),
                r.qual,
            ));
            Ok(())
        })
        .unwrap();
        v
    }

    /// Chunks cut at every given size must give the sequential result,
    /// whether line starts are known (mapped, streams) or assumed (BGZF).
    #[test]
    fn chunked_matches_sequential() {
        let data: &[u8] = b">a desc\nACGTNN\nNNac\r\n>b\n\n>c x\r\nNNNN\nnnA>GT\n>d\n>e long header here\nAC\nGTNNNNNNNNNNNNNNNNNNNNNN\nNA\n>f\nACNN\n>g\nACGTNN\n>s1\nACGT \nAC\t \r\nNN \n>s2\nAC GT\nACGT\n>s3\nACGT\nACG\tN\nN  \n>s4\nAN \r\n \n";
        for want in [
            Want::default(),
            Want {
                comp: true,
                runs: true,
                lines: true,
                qual: true,
            },
        ] {
            let want_v = serial(data, want);
            for size in 1..data.len() + 1 {
                for assume in [false, true] {
                    let mut got = vec![];
                    let mut m = Merger::new(want, |r: &RecInfo| {
                        got.push((
                            r.head.to_vec(),
                            r.len,
                            *r.comp,
                            r.runs.to_vec(),
                            r.offset,
                            r.lines.clone(),
                            r.qual,
                        ));
                        Ok(())
                    });
                    let mut prev = b'\n';
                    for c in data.chunks(size) {
                        let ls = assume || prev == b'\n';
                        prev = c[c.len() - 1];
                        m.push(scan_chunk(c, ls, want), c).unwrap();
                    }
                    m.emit().unwrap();
                    assert_eq!(got, want_v, "chunk size {size}, assumed {assume}");
                }
            }
        }
    }

    /// A BGZF file read by `fastq_records` (inflated in its workers, or
    /// streamed once the reader is far in) gives the reads the sequential
    /// reader gives, from wherever the reader had got to.
    #[test]
    fn fastq_records_bgzf_file() {
        use std::io::Write;
        let dir = std::env::temp_dir().join(format!("mmft-test-bgzf-fq-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("r.fq.gz");
        let mut rng = crate::util::Rng::new(3);
        let mut text = Vec::new();
        for i in 0..30_000 {
            let n = 1 + rng.below(350) as usize;
            text.extend_from_slice(format!("@r{i} x\n").as_bytes());
            text.extend((0..n).map(|_| b"ACGTN"[rng.below(5) as usize]));
            text.extend_from_slice(b"\n+\n");
            // '@' quality lines make wrong guesses likely
            text.extend((0..n).map(|_| b"@@#I5"[rng.below(5) as usize]));
            text.push(b'\n');
        }
        let mut w = bgzf::ParWriter::new(Box::new(File::create(&path).unwrap()), 2, 1);
        w.write_all(&text).unwrap();
        w.finish().unwrap();
        let mut all = Vec::new();
        let mut r = Reader::new(io::Cursor::new(text.clone()));
        while let Some(x) = r.next().unwrap() {
            all.push((x.head.to_vec(), x.raw.to_vec(), x.qual.unwrap().to_vec()));
        }
        for skip in [0, 1, 9_000, 25_000] {
            for threads in [1, 4] {
                let mut r = input::open_reader(&path, threads).unwrap();
                for _ in 0..skip {
                    r.next().unwrap();
                }
                let mut got = Vec::new();
                fastq_records(
                    &mut r,
                    threads,
                    || (),
                    Vec::new,
                    |_, o: &mut Vec<_>, rec| {
                        o.push((rec.head.to_vec(), rec.seq.to_vec(), rec.qual.to_vec()))
                    },
                    |o| {
                        got.extend(o);
                        Ok(true)
                    },
                )
                .unwrap();
                assert!(got == all[skip..], "skip {skip}, {threads} threads");
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// Malformed FASTQ gives the same `ParseError` (kind and offset) from
    /// the sequential reader, the streaming reader, `fastq_records` at any
    /// chunking and thread count, and the parallel scan.
    #[test]
    fn errors_agree() {
        use crate::io::fasta::{ParseError, ParseErrorKind as K};
        let good = "@a\nAC\n+\nII\n"; // 11 bytes
        let cases: &[(&str, K, u64)] = &[
            ("@a\nACGT\n+\nIII\n", K::UnequalLengths, 0),
            ("@b\nACGT\n+\nIII\n", K::UnequalLengths, 11),
            ("@b\nACGT\nX\nIIII\n", K::NoSeparator, 11),
            // a `\r` inside a line is part of it: only one ending a line
            // goes with the line break (mmkt found the parallel parse
            // dropping them all, so these passed there)
            ("@b\nAC\rGT\n+\nIIII\n", K::UnequalLengths, 11),
            ("@b\nACGT\n+\nII\rII\n", K::UnequalLengths, 11),
            ("@b\nACGT\r\r\n+\nIIII\r\n", K::UnequalLengths, 11),
            ("@b\nACGT", K::Truncated, 11),
            ("@b\nACGT\n", K::Truncated, 11),
            ("@b\nACGT\n+", K::Truncated, 11),
            ("@b", K::Truncated, 11),
            (
                "xyz\n",
                K::InvalidStart {
                    expected: b'@',
                    found: b'x',
                },
                11,
            ),
        ];
        let pe = |e: anyhow::Error| *e.downcast_ref::<ParseError>().expect("a ParseError");
        for &(bad, kind, offset) in cases {
            let text = if offset == 0 {
                bad.to_string()
            } else {
                format!("{good}{bad}")
            };
            let data = text.as_bytes().to_vec();
            let want = ParseError { kind, offset };
            let mut r = Reader::new(io::Cursor::new(data.clone()));
            let e = loop {
                match r.next() {
                    Ok(Some(_)) => {}
                    Ok(None) => panic!("{text:?} read"),
                    Err(e) => break e,
                }
            };
            assert_eq!(pe(e), want, "reader, {text:?}");
            let mut r = Reader::new(io::Cursor::new(data.clone()));
            let mut head = Vec::new();
            let e = loop {
                match r.next_streaming(&mut head, |_| Ok(())) {
                    Ok(true) => {}
                    Ok(false) => panic!("{text:?} streamed"),
                    Err(e) => break e,
                }
            };
            assert_eq!(pe(e), want, "streaming, {text:?}");
            let mut r = Reader::new(io::Cursor::new(data.clone()));
            let mut head = Vec::new();
            let e = loop {
                match r.next_len(&mut head) {
                    Ok(Some(_)) => {}
                    Ok(None) => panic!("{text:?} measured"),
                    Err(e) => break e,
                }
            };
            assert_eq!(pe(e), want, "next_len, {text:?}");
            for size in 1..data.len() + 1 {
                for threads in [1, 3] {
                    let src: Box<dyn Read + Send> = Box::new(io::Cursor::new(data.clone()));
                    let e = fastq_records_in(
                        Rest::Stream(Vec::new(), Some(src)),
                        0,
                        None,
                        threads,
                        size,
                        || (),
                        || (),
                        |_, _, _| {},
                        |_| Ok(true),
                    )
                    .unwrap_err();
                    assert_eq!(pe(e), want, "fastq_records, {text:?}, {size}, {threads}");
                }
                let e = chunked_fq(&data, Want::default(), size, false).unwrap_err();
                assert_eq!(pe(e), want, "scan, {text:?}, {size}");
            }
        }
    }

    fn chunked_fq(data: &[u8], want: Want, size: usize, known: bool) -> Result<Vec<Rec>> {
        let mut got = vec![];
        let mut m = FqMerger::new(want, |r: &RecInfo| {
            got.push((
                r.head.to_vec(),
                r.len,
                *r.comp,
                r.runs.to_vec(),
                r.offset,
                r.lines.clone(),
                r.qual,
            ));
            Ok(())
        });
        let mut prev = b'\n';
        for c in data.chunks(size) {
            let ls = known && prev == b'\n';
            prev = c[c.len() - 1];
            m.push(fq_chunk(c, ls, want), c)?;
        }
        m.finish()?;
        drop(m);
        Ok(got)
    }

    /// FASTQ cut at every chunk size gives the sequential reader's records,
    /// and malformed FASTQ fails both ways.
    #[test]
    fn fastq_chunked_matches_sequential() {
        let good: [&[u8]; 4] = [
            b"@r1 desc\nACGT\n+\n@@@@\n@r2\r\nAC\r\n+r2\r\nI@\r\n\n\n@e\n\n+\n\n@r3\nNNAcgn\n+\n@+@+@+\n@last\nGT\n+\nII",
            b"@a\nACGTNNNN\n+\n@III@III\n@b\nN\n+\n@\n@c\nAC\n+\n@@\n",
            b"@x\n\n+\n\n",
            b"@only\nACGT\n+\n+@+@\n",
        ];
        for data in good {
            for want in [
                Want::default(),
                Want {
                    comp: true,
                    runs: true,
                    lines: false,
                    qual: false,
                },
                Want {
                    qual: true,
                    ..Want::default()
                },
            ] {
                let want_v = serial(data, want);
                for size in 1..data.len() + 1 {
                    for known in [false, true] {
                        let got = chunked_fq(data, want, size, known).unwrap();
                        assert_eq!(got, want_v, "chunk size {size}, line starts known {known}");
                    }
                }
            }
        }
        let bad: [&[u8]; 6] = [
            b"@a\nACGT\n+\nIII\n@b\nA\n+\nI\n",
            b"@a\nACGT\nIIII\n",
            b"@a\nACGT\n+\nIIII\nX\n",
            b"@a\nAC\n+\nII\n@b\nACGT\n",
            b"@a\nACGT\n+",
            b"@a\nAC\n+\nII\n@b",
        ];
        for data in bad {
            let r = Reader::new(io::Cursor::new(data.to_vec()));
            assert!(sequential(r, Want::default(), |_| Ok(())).is_err());
            for size in 1..data.len() + 1 {
                for known in [false, true] {
                    assert!(chunked_fq(data, Want::default(), size, known).is_err());
                }
            }
        }
    }

    /// Every way of reading FASTQ gives a read the same length: its
    /// sequence line less a `\r` ending it, as long as its quality line,
    /// whatever else is in the line.
    #[test]
    fn fastq_lengths_agree_on_every_path() {
        let data: &[u8] = b"@a\nACGT\n+\nIIII\n@b\r\nAC\r\n+\r\nII\r\n@c\nAC\rGT\n+\nII\rII\n@d\nAC GT\n+\nIIIII\n@e\nACGT\r\r\n+\nIIII\r\r\n@f\n\n+\n\n@g\nACG\t\n+\nIIII\n@last\nGT\r\n+\nII\r";
        let want: Vec<u64> = vec![4, 2, 5, 5, 5, 0, 4, 2];
        let mut r = Reader::new(io::Cursor::new(data.to_vec()));
        let mut got = Vec::new();
        while let Some(rec) = r.next().unwrap() {
            assert_eq!(rec.raw.len(), rec.qual.unwrap().len());
            got.push(rec.seq_len() as u64);
        }
        assert_eq!(got, want, "Reader::next");
        let mut r = Reader::new(io::Cursor::new(data.to_vec()));
        let (mut head, mut got) = (Vec::new(), Vec::new());
        while let Some(n) = r.next_len(&mut head).unwrap() {
            got.push(n);
        }
        assert_eq!(got, want, "next_len");
        for w in [
            Want::default(),
            Want {
                comp: true,
                runs: true,
                ..Want::default()
            },
            Want {
                qual: true,
                ..Want::default()
            },
        ] {
            let serial: Vec<u64> = serial(data, w).iter().map(|r| r.1).collect();
            assert_eq!(serial, want, "scan, sequential");
            for size in 1..data.len() + 1 {
                for known in [false, true] {
                    let got: Vec<u64> = chunked_fq(data, w, size, known)
                        .unwrap()
                        .iter()
                        .map(|r| r.1)
                        .collect();
                    assert_eq!(got, want, "scan, chunks of {size}");
                }
            }
        }
        for size in 1..data.len() + 1 {
            for threads in [1, 3] {
                let src: Box<dyn Read + Send> = Box::new(io::Cursor::new(data.to_vec()));
                let mut got = Vec::new();
                fastq_records_in(
                    Rest::Stream(Vec::new(), Some(src)),
                    0,
                    None,
                    threads,
                    size,
                    || (),
                    Vec::new,
                    |_, o: &mut Vec<u64>, r: &FqRec| {
                        assert_eq!(r.seq.len(), r.qual.len());
                        o.push(r.seq.len() as u64)
                    },
                    |o| {
                        got.extend(o);
                        Ok(true)
                    },
                )
                .unwrap();
                assert_eq!(
                    got, want,
                    "fastq_records, chunks of {size}, {threads} threads"
                );
            }
        }
    }

    /// The record pipeline sees every record, in order, at any chunk size
    /// and thread count, and stops where asked.
    #[test]
    fn fastq_records_any_chunking() {
        let data: &[u8] = b"@r1 desc\nACGT\n+\n@@@@\n@r2\r\nAC\r\n+r2\r\nI@\r\n\n\n@e\n\n+\n\n@r3\nNNAcgn\n+\n@+@+@+\n@last\nGT\n+\nII";
        let mut want = Vec::new();
        let mut r = Reader::new(io::Cursor::new(data.to_vec()));
        while let Some(rec) = r.next().unwrap() {
            want.push((
                rec.head.to_vec(),
                rec.raw.to_vec(),
                rec.qual.unwrap().to_vec(),
            ));
        }
        assert_eq!(want.len(), 5);
        for size in 1..data.len() + 1 {
            for threads in [1, 3] {
                for stop_after in [usize::MAX, 2] {
                    let mut got = Vec::new();
                    let src: Box<dyn Read + Send> = Box::new(io::Cursor::new(data.to_vec()));
                    fastq_records_in(
                        Rest::Stream(Vec::new(), Some(src)),
                        0,
                        None,
                        threads,
                        size,
                        || (),
                        Vec::new,
                        |_, o: &mut Vec<(Vec<u8>, Vec<u8>, Vec<u8>)>, r: &FqRec| {
                            o.push((r.head.to_vec(), r.seq.to_vec(), r.qual.to_vec()))
                        },
                        |o| {
                            for x in o {
                                if got.len() < stop_after {
                                    got.push(x);
                                }
                            }
                            Ok(got.len() < stop_after)
                        },
                    )
                    .unwrap();
                    let n = want.len().min(stop_after);
                    assert_eq!(got, want[..n], "chunk size {size}, {threads} threads");
                }
            }
        }
        let bad = b"@a\nAC\n+\nII\n@b\nACGT\n+\nIII\n".to_vec();
        for size in 1..bad.len() + 1 {
            let src: Box<dyn Read + Send> = Box::new(io::Cursor::new(bad.clone()));
            let r = fastq_records_in(
                Rest::Stream(Vec::new(), Some(src)),
                0,
                None,
                2,
                size,
                || (),
                || (),
                |_, _, _| {},
                |_| Ok(true),
            );
            assert!(r.is_err(), "chunk size {size}");
        }
    }
}
