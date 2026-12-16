//! FASTA records in pieces, on every core: [`fasta_pieces`], re-exported as
//! [`crate::fasta_pieces`].
//!
//! A FASTA record can be a whole chromosome, so records can't be handed to
//! threads whole, as FASTQ reads are ([`crate::fastq_records`]). Instead
//! the input is cut into chunks at arbitrary bytes, as for [`crate::scan`]:
//! 4 MiB pieces of a mapped file, BGZF jobs (inflated by the worker that
//! then reads them), 4 MiB reads of a stream. Each worker hands `work` the
//! pieces of the records in its chunk, so a record that crosses chunks
//! comes in several pieces, from different workers, in order.
//!
//! # How it works
//!
//! A worker can't know what came before its chunk, so it assumes the
//! likely: that the chunk doesn't start inside a header line. The rest
//! then follows from the chunk alone. The bytes before its first `>` at a
//! line start continue the record already open (the *lead*), and the
//! records after that are read whole. Whether the chunk starts a line is
//! known from the byte before it, except for BGZF jobs, where a `>` first
//! is taken to start a record.
//!
//! The calling thread takes the chunks in order and checks that guess.
//! Where it was wrong, which needs a cut inside a header line, it reads
//! the lead again itself (or the whole chunk, if a BGZF job's first `>`
//! didn't start a record) and drops the worker's version. It also makes
//! the few pieces no worker can: the first piece of a record whose header
//! was cut, and the empty last piece of a record that ends where a chunk
//! or the input does.

use super::bgzf;
use super::fasta::{desc_of, id_of, trim_cr, Format, Reader, Rest};
use super::input;
use super::progress::{self, Counter};
use super::scan::{mapped, streamed, Stopped, CHUNK};
use crate::seq;
use anyhow::{bail, Context, Result};
use memchr::memchr;
use std::borrow::Cow;
use std::fs::File;
use std::io::{self, Read};
use std::marker::PhantomData;

/// A piece of a FASTA record, for [`fasta_pieces`].
///
/// A record comes as one or more pieces, in order: the first has its
/// `head`, the last has `last` set (one piece can be both), and their
/// `raw` bytes, joined, are the record's [`crate::Record::raw`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Piece<'a> {
    /// on a record's first piece only: its header, without the `>` and
    /// line ending (as [`crate::Record::head`])
    pub head: Option<&'a [u8]>,
    /// raw sequence bytes, line breaks and all; may be empty. A piece can
    /// end between the `\r` and `\n` of a line break
    pub raw: &'a [u8],
    /// this is the record's last piece
    pub last: bool,
}

impl<'a> Piece<'a> {
    /// Sequence ID, on a record's first piece: the header up to the first
    /// space or tab.
    #[inline]
    pub fn id(&self) -> Option<&'a [u8]> {
        self.head.map(id_of)
    }

    /// Everything in the header after the ID (and its separator), on a
    /// record's first piece, if there is anything.
    #[inline]
    pub fn desc(&self) -> Option<&'a [u8]> {
        self.head.and_then(desc_of)
    }

    /// Bases in this piece: `raw` less line breaks, spaces and tabs (as
    /// [`crate::Record::seq_len`] counts them; the pieces' counts add up
    /// to the record's).
    #[inline]
    pub fn seq_len(&self) -> usize {
        self.raw.len() - seq::count_non_bases(self.raw)
    }

    /// This piece's bases, without line breaks or spaces: lent as they are
    /// when there is nothing else between the first and last base, else
    /// copied.
    pub fn bases(&self) -> Cow<'a, [u8]> {
        let mut t = self.raw;
        while let [b, rest @ ..] = t {
            if seq::is_base(*b) {
                break;
            }
            t = rest;
        }
        while let [rest @ .., b] = t {
            if seq::is_base(*b) {
                break;
            }
            t = rest;
        }
        if seq::find_non_base(t).is_none() {
            return Cow::Borrowed(t);
        }
        let mut v = Vec::with_capacity(t.len());
        seq::strip_non_bases(t, &mut v);
        Cow::Owned(v)
    }

    /// Appends this piece's bases to `out` (so a record's pieces, pushed
    /// in turn, give [`crate::Record::bases`]).
    #[inline]
    pub fn push_bases(&self, out: &mut Vec<u8>) {
        seq::strip_non_bases(self.raw, out);
    }
}

/// The empty last piece of a record that ended where a chunk did.
const END: Piece<'static> = Piece {
    head: None,
    raw: b"",
    last: true,
};

/// Runs `work` on the records of a FASTA reader in parallel, in pieces.
///
/// The input is cut into chunks of about 4 MiB at arbitrary bytes, and
/// each worker hands `work` the [`Piece`]s of the records in its chunk,
/// adding to the chunk's `O` (made by `make`; worker state from `init`).
/// `emit` gets the outputs in input order on the calling thread, and
/// returns false to stop reading. So every thread reads part of a long
/// chromosome, and short records cost one `work` call each, as a whole
/// piece. `threads` 0 means [`crate::default_threads`].
///
/// A record's pieces come in order: the first has its `head`, the last has
/// `last` set (one piece can be both), and their `raw` bytes, joined, are
/// the record's [`crate::Record::raw`], as [`Reader::next`] gives it. A
/// record's pieces can be in different outputs, so put together what
/// spans pieces in `emit`, as below. A piece can be empty. The calling
/// thread makes an output of its own for the pieces no worker can make
/// (the first piece of a record whose header a cut split; the empty last
/// piece of a record that ends where a chunk or the input does), so
/// `emit` can get more outputs than there are chunks. Every output has at
/// least one piece.
///
/// Results never depend on `threads` or on where the input was cut. A
/// worker guesses that its chunk doesn't start inside a header line; where
/// that is wrong, the calling thread reads the chunk's start again itself
/// and drops the worker's output, so keep `work`'s effects in `O`.
///
/// Reads the rest of `r`, which must be FASTA (or empty); GenBank/EMBL is
/// read as the FASTA it converts to. A BGZF file opened by path (as
/// [`crate::open`] does) is inflated by the workers, each reading what it
/// inflated.
///
/// Here, each record's length and GC count:
///
/// ```
/// let fa = b">chr1 x\nACGT\nGGCC\n>chr2\nAATT\n".to_vec();
/// let mut r = mmft::Reader::new(std::io::Cursor::new(fa));
/// // per record: ID, bases, G+C
/// let mut recs: Vec<(Vec<u8>, usize, usize)> = Vec::new();
/// mmft::fasta_pieces(
///     &mut r,
///     4,
///     || (),     // each worker's state: none needed
///     Vec::new,  // a chunk's output: a row per piece
///     |_, rows: &mut Vec<(Option<Vec<u8>>, usize, usize)>, p| {
///         let gc = p.raw.iter().filter(|b| b"GCgc".contains(b)).count();
///         rows.push((p.id().map(<[u8]>::to_vec), p.seq_len(), gc));
///     },
///     |rows| {
///         for (id, n, gc) in rows {
///             match id {
///                 // a record's first piece
///                 Some(id) => recs.push((id, n, gc)),
///                 // more of the record before
///                 None => {
///                     let last = recs.last_mut().unwrap();
///                     last.1 += n;
///                     last.2 += gc;
///                 }
///             }
///         }
///         Ok(true) // false stops reading
///     },
/// )?;
/// assert_eq!(recs, [(b"chr1".to_vec(), 8, 6), (b"chr2".to_vec(), 4, 0)]);
/// # Ok::<(), anyhow::Error>(())
/// ```
pub fn fasta_pieces<S, O, N, M, W, E>(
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
    W: Fn(&mut S, &mut O, &Piece) + Sync,
    E: FnMut(O) -> Result<bool>,
{
    let threads = crate::util::threads_or_default(threads);
    match r.peek_format()? {
        None => return Ok(()),
        Some(Format::Fastq) => bail!("fasta_pieces needs FASTA input, not FASTQ"),
        Some(Format::Fasta) => {}
    }
    let progress = r.progress();
    let (rest, base) = r.take_rest();
    pieces_in(rest, base, progress, threads, CHUNK, init, make, work, emit)
}

/// Where the first `>` at a line start is in `d`, from `from` (at least
/// 1) on; `d.len()` if there is none.
#[inline]
fn next_start(d: &[u8], mut from: usize) -> usize {
    debug_assert!(from >= 1);
    while let Some(k) = memchr(b'>', d.get(from..).unwrap_or_default()) {
        let p = from + k;
        if d[p - 1] == b'\n' {
            return p;
        }
        from = p + 1;
    }
    d.len()
}

/// Hands `put` the pieces of the records in `b`, which starts with a
/// record's `>`; `more`: a record starts right after `b`. Returns where a
/// header line left open at the end of `b` starts (after its `>`), if one
/// is.
fn records(b: &[u8], more: bool, put: &mut impl FnMut(&Piece)) -> Option<usize> {
    let mut i = 0;
    loop {
        let Some(k) = memchr(b'\n', &b[i + 1..]) else {
            return Some(i + 1);
        };
        let hend = i + 1 + k;
        let e = next_start(b, hend + 1);
        put(&Piece {
            head: Some(trim_cr(&b[i + 1..hend])),
            raw: &b[hend + 1..e],
            last: e < b.len() || more,
        });
        if e == b.len() {
            return None;
        }
        i = e;
    }
}

/// What a worker made of its chunk.
struct Chunk<O> {
    /// it took the chunk to start with a record's `>`
    head_first: bool,
    /// otherwise, the output for the chunk's lead, `..lead_end`: taken to
    /// continue the open record's sequence
    lead: Option<O>,
    lead_end: usize,
    /// the output for the records from `lead_end` on
    rest: Option<O>,
    /// where a header line the chunk ends inside starts (after its `>`);
    /// None if it ends in a record's sequence
    tail_head: Option<usize>,
}

/// A worker's pieces of chunk `d`, which starts a line if `ls`, taken not
/// to start inside a header line.
fn work_chunk<S, O>(
    st: &mut S,
    d: &[u8],
    ls: bool,
    make: &impl Fn() -> O,
    work: &impl Fn(&mut S, &mut O, &Piece),
) -> Chunk<O> {
    let mut c = Chunk {
        head_first: ls && d.first() == Some(&b'>'),
        lead: None,
        lead_end: 0,
        rest: None,
        tail_head: None,
    };
    if d.is_empty() {
        return c;
    }
    if !c.head_first {
        c.lead_end = next_start(d, 1);
        let mut o = make();
        work(
            st,
            &mut o,
            &Piece {
                head: None,
                raw: &d[..c.lead_end],
                last: c.lead_end < d.len(),
            },
        );
        c.lead = Some(o);
    }
    let le = c.lead_end;
    if le < d.len() {
        let mut o = None;
        c.tail_head = records(&d[le..], false, &mut |p| {
            work(st, o.get_or_insert_with(make), p)
        })
        .map(|k| le + k);
        c.rest = o;
    }
    c
}

#[cfg(test)]
pub(crate) mod count {
    //! How often the calling thread had to step in (tests check that they
    //! reach every case).
    use std::sync::atomic::AtomicUsize;
    pub static REDO_LEAD: AtomicUsize = AtomicUsize::new(0);
    pub static REDO_ALL: AtomicUsize = AtomicUsize::new(0);
    pub static END_AT_CUT: AtomicUsize = AtomicUsize::new(0);
    pub static HEAD_AT_CUT: AtomicUsize = AtomicUsize::new(0);
}

macro_rules! counted {
    ($c:ident) => {
        #[cfg(test)]
        count::$c.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    };
}

/// The calling thread's side: the state of the input read so far, and the
/// outputs handed on in order.
struct Merge<'a, S, O, M, W, E> {
    /// the calling thread's own worker state
    st: S,
    make: &'a M,
    work: &'a W,
    emit: E,
    /// a record's first piece is out, and its last isn't yet
    open: bool,
    /// the input so far ends inside a header line, whose bytes are `head`
    in_head: bool,
    head: Vec<u8>,
    /// the last byte so far (`\n` at the start)
    prev: u8,
    _o: PhantomData<fn() -> O>,
}

impl<S, O, M, W, E> Merge<'_, S, O, M, W, E>
where
    M: Fn() -> O,
    W: Fn(&mut S, &mut O, &Piece),
    E: FnMut(O) -> Result<bool>,
{
    fn give(&mut self, o: O) -> Result<()> {
        if (self.emit)(o)? {
            Ok(())
        } else {
            Err(Stopped.into())
        }
    }

    /// One piece, as an output of its own.
    fn one(&mut self, p: &Piece) -> Result<()> {
        let mut o = (self.make)();
        (self.work)(&mut self.st, &mut o, p);
        self.give(o)
    }

    /// Reads `d[..upto]` here, from the state so far; `upto < d.len()`
    /// only where a record starts at `upto`.
    fn serial(&mut self, d: &[u8], upto: usize) -> Result<()> {
        let (b, more) = (&d[..upto], upto < d.len());
        let (make, work) = (self.make, self.work);
        let Merge {
            st,
            open,
            in_head,
            head,
            prev,
            ..
        } = self;
        let mut o = None;
        let mut put = |p: &Piece| work(st, o.get_or_insert_with(make), p);
        let mut i = b.len();
        if b.is_empty() {
        } else if *in_head {
            match memchr(b'\n', b) {
                None => head.extend_from_slice(b),
                Some(f) => {
                    counted!(HEAD_AT_CUT);
                    head.extend_from_slice(&b[..f]);
                    *in_head = false;
                    let e = next_start(b, f + 1);
                    let last = e < b.len() || more;
                    put(&Piece {
                        head: Some(trim_cr(head)),
                        raw: &b[f + 1..e],
                        last,
                    });
                    *open = !last;
                    i = e;
                }
            }
        } else if *prev == b'\n' && b[0] == b'>' {
            if *open {
                put(&END);
                *open = false;
            }
            i = 0;
        } else {
            if !*open {
                bail!("internal error: FASTA sequence before the first record");
            }
            let e = next_start(b, 1);
            let last = e < b.len() || more;
            put(&Piece {
                head: None,
                raw: &b[..e],
                last,
            });
            *open = !last;
            i = e;
        }
        if i < b.len() {
            match records(&b[i..], more, &mut put) {
                Some(k) => {
                    (*in_head, *open) = (true, false);
                    head.clear();
                    head.extend_from_slice(&b[i + k..]);
                }
                None => *open = !more,
            }
        }
        if let Some(o) = o {
            self.give(o)?;
        }
        Ok(())
    }

    /// Reads all of chunk `d` here.
    fn whole(&mut self, d: &[u8]) -> Result<()> {
        if let Some(&last) = d.last() {
            self.serial(d, d.len())?;
            self.prev = last;
        }
        Ok(())
    }

    /// Takes a worker's chunk `d`, in order.
    fn take(&mut self, c: Chunk<O>, d: &[u8]) -> Result<()> {
        let Some(&last) = d.last() else {
            return Ok(());
        };
        let starts = self.prev == b'\n' && d[0] == b'>';
        if !self.in_head && c.head_first == starts && (starts || self.open) {
            // the worker's guess holds
            if starts && self.open {
                counted!(END_AT_CUT);
                self.open = false;
                self.one(&END)?;
            }
            if let Some(o) = c.lead {
                self.give(o)?;
            }
        } else if c.head_first {
            // a BGZF job whose first `>` didn't start a record
            counted!(REDO_ALL);
            return self.whole(d);
        } else {
            // the lead was the end of a header line (and the start of its
            // record's sequence)
            counted!(REDO_LEAD);
            if c.lead_end == d.len() {
                return self.whole(d);
            }
            self.serial(d, c.lead_end)?;
        }
        if let Some(o) = c.rest {
            self.give(o)?;
        }
        match c.tail_head {
            Some(k) => {
                (self.in_head, self.open) = (true, false);
                self.head.clear();
                self.head.extend_from_slice(&d[k..]);
            }
            None => (self.in_head, self.open) = (false, true),
        }
        self.prev = last;
        Ok(())
    }

    /// At the end of the input.
    fn finish(&mut self) -> Result<()> {
        if self.in_head {
            // a header line with no line break, at the end
            self.in_head = false;
            let h = std::mem::take(&mut self.head);
            self.one(&Piece {
                head: Some(trim_cr(&h)),
                raw: b"",
                last: true,
            })?;
        } else if self.open {
            self.open = false;
            self.one(&END)?;
        }
        Ok(())
    }
}

/// `fasta_pieces` on what `take_rest` gave, with chunks of `size` bytes
/// (BGZF jobs aside).
#[allow(clippy::too_many_arguments)]
fn pieces_in<S, O, N, M, W, E>(
    rest: Rest,
    base: u64,
    progress: Option<Counter>,
    threads: usize,
    size: usize,
    init: N,
    make: M,
    work: W,
    emit: E,
) -> Result<()>
where
    O: Send,
    N: Fn() -> S + Sync,
    M: Fn() -> O + Sync,
    W: Fn(&mut S, &mut O, &Piece) + Sync,
    E: FnMut(O) -> Result<bool>,
{
    let mut m = Merge {
        st: init(),
        make: &make,
        work: &work,
        emit,
        open: false,
        in_head: false,
        head: Vec::new(),
        prev: b'\n',
        _o: PhantomData,
    };
    let chunk = |st: &mut S, d: &[u8], ls: bool| work_chunk(st, d, ls, &make, &work);
    let r = match rest {
        Rest::Mapped(map, from) => mapped(
            &map,
            from,
            threads,
            size,
            progress.as_ref(),
            &init,
            chunk,
            |c, d| m.take(c, d),
        ),
        Rest::Stream(first, src) => {
            streamed(first, src, threads, size, &init, chunk, |c, d| m.take(c, d))
        }
        Rest::Bgzf(path) if threads <= 1 => {
            // one thread: inflating on a helper thread overlaps better
            let (mut src, _) = input::open_with(&path, 1, progress)?;
            io::copy(&mut (&mut src).take(base), &mut io::sink())?;
            streamed(
                Vec::new(),
                Some(src),
                threads,
                size,
                &init,
                chunk,
                |c, d| m.take(c, d),
            )
        }
        Rest::Bgzf(path) => {
            // inflated and read by the same worker, a job at a time; the
            // records start at `base`
            let file =
                File::open(&path).with_context(|| format!("cannot open {}", path.display()))?;
            let mut at = 0u64;
            bgzf::par_map(
                progress::counted(Box::new(file), progress.as_ref(), 0),
                threads,
                &init,
                |st, d| chunk(st, d, true),
                |d, c| {
                    let s = at;
                    at += d.len() as u64;
                    if at <= base {
                        return Ok(());
                    }
                    if s < base {
                        return m.whole(&d[(base - s) as usize..]);
                    }
                    m.take(c, d)
                },
            )
        }
    };
    match r.and_then(|()| m.finish()) {
        Err(e) if e.is::<Stopped>() => Ok(()),
        r => r,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::Ordering::Relaxed;

    struct Rng(u64);

    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }

        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }

        fn pick(&mut self, s: &[u8]) -> u8 {
            s[self.below(s.len() as u64) as usize]
        }
    }

    /// Random FASTA with the awkward parts: blank space before the first
    /// record, CRLF, blank lines, `>`, `\r`, spaces and tabs inside headers
    /// and sequence lines, empty records, long lines, and at the end a
    /// header or sequence line with no line break.
    fn text(rng: &mut Rng) -> Vec<u8> {
        let mut t = Vec::new();
        for _ in 0..rng.below(3) {
            t.push(rng.pick(b"\n \t\r"));
        }
        let n = 1 + rng.below(8);
        let eol = |rng: &mut Rng| -> &'static [u8] {
            if rng.below(3) == 0 {
                b"\r\n"
            } else {
                b"\n"
            }
        };
        for r in 0..n {
            let last = r == n - 1;
            t.push(b'>');
            for _ in 0..rng.below(12) {
                t.push(rng.pick(b"ab >\t\r1"));
            }
            if last && rng.below(8) == 0 {
                break;
            }
            t.extend_from_slice(eol(rng));
            let lines = rng.below(5);
            for l in 0..lines {
                let len = if rng.below(10) == 0 {
                    50 + rng.below(300)
                } else {
                    rng.below(14)
                };
                for _ in 0..len {
                    t.push(rng.pick(b"ACGTNacgt>> \t\r"));
                }
                if last && l == lines - 1 && rng.below(4) == 0 {
                    break;
                }
                t.extend_from_slice(eol(rng));
                if rng.below(6) == 0 {
                    t.push(b'\n');
                }
            }
        }
        t
    }

    /// A record as the tests compare them: head, raw, bases (by
    /// `push_bases`, and by `bases`) and length.
    type Rec = (Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>, usize);

    /// The records as `Reader::next` reads them.
    fn reference(t: &[u8]) -> Vec<Rec> {
        let mut r = Reader::new(io::Cursor::new(t.to_vec()));
        let mut v = Vec::new();
        while let Some(rec) = r.next().unwrap() {
            let b = rec.bases().to_vec();
            v.push((
                rec.head.to_vec(),
                rec.raw.to_vec(),
                b.clone(),
                b,
                rec.seq_len(),
            ));
        }
        v
    }

    /// The records `pieces_in` gives, checking that the pieces keep the
    /// rules on the way.
    fn collect(rest: Rest, base: u64, threads: usize, size: usize) -> Vec<Rec> {
        type Row = (Option<Vec<u8>>, Vec<u8>, bool, Vec<u8>, Vec<u8>, usize);
        let mut recs: Vec<Rec> = Vec::new();
        let mut open = false;
        pieces_in(
            rest,
            base,
            None,
            threads,
            size,
            || (),
            Vec::new,
            |_, o: &mut Vec<Row>, p| {
                let mut pushed = Vec::new();
                p.push_bases(&mut pushed);
                o.push((
                    p.head.map(<[u8]>::to_vec),
                    p.raw.to_vec(),
                    p.last,
                    pushed,
                    p.bases().to_vec(),
                    p.seq_len(),
                ));
            },
            |o| {
                assert!(!o.is_empty(), "an output with no pieces");
                for (h, raw, last, pushed, bases, n) in o {
                    match h {
                        Some(h) => {
                            assert!(!open, "a record began before the last one ended");
                            recs.push((h, raw, pushed, bases, n));
                        }
                        None => {
                            assert!(open, "a piece outside a record");
                            let r = recs.last_mut().unwrap();
                            r.1.extend(raw);
                            r.2.extend(pushed);
                            r.3.extend(bases);
                            r.4 += n;
                        }
                    }
                    open = !last;
                }
                Ok(true)
            },
        )
        .unwrap();
        assert!(!open, "the last record has no last piece");
        recs
    }

    fn rest_of(mut r: Reader) -> (Rest, u64) {
        assert_eq!(r.peek_format().unwrap(), Some(Format::Fasta));
        r.take_rest()
    }

    fn show(t: &[u8]) -> String {
        format!("{:?}", String::from_utf8_lossy(t))
    }

    #[test]
    fn pieces_join_into_the_records_next_reads() {
        let dir = std::env::temp_dir().join(format!("mmft-pieces-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (fa, gz) = (dir.join("t.fa"), dir.join("t.fa.gz"));
        let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
        let mut c = mmio::bgzf::Compressor::new(mmio::bgzf::DEFAULT_LEVEL);
        let mut runs = 0;
        for case in 0..400 {
            let t = text(&mut rng);
            let want = reference(&t);
            std::fs::write(&fa, &t).unwrap();
            // BGZF in blocks of 0-7 bytes, so its jobs (32 blocks) start
            // anywhere
            let mut z = Vec::new();
            let mut at = 0;
            while at < t.len() {
                let n = (rng.below(8) as usize).min(t.len() - at);
                c.block(&t[at..at + n], &mut z);
                at += n;
            }
            z.extend_from_slice(&bgzf::EOF_BLOCK);
            std::fs::write(&gz, &z).unwrap();
            for threads in [1, 3] {
                for size in [1, 2, 3, 4, 5, 7, 11, 16, 64, 1 << 20] {
                    let r = Reader::with_capacity(io::Cursor::new(t.clone()), 16);
                    let (rest, base) = rest_of(r);
                    assert!(matches!(rest, Rest::Stream(..)));
                    let got = collect(rest, base, threads, size);
                    assert!(
                        got == want,
                        "case {case}: stream, size {size}, {threads} threads: {}",
                        show(&t)
                    );
                    let map = unsafe { memmap2::Mmap::map(&File::open(&fa).unwrap()) }.unwrap();
                    let (rest, base) = rest_of(Reader::from_mmap(map));
                    assert!(matches!(rest, Rest::Mapped(..)));
                    let got = collect(rest, base, threads, size);
                    assert!(
                        got == want,
                        "case {case}: mapped, size {size}, {threads} threads: {}",
                        show(&t)
                    );
                    runs += 2;
                }
                let (rest, base) = rest_of(crate::open_with_threads(&gz, 1).unwrap());
                assert!(matches!(rest, Rest::Bgzf(..)));
                let got = collect(rest, base, threads, 5);
                assert!(
                    got == want,
                    "case {case}: BGZF, {threads} threads: {}",
                    show(&t)
                );
                runs += 1;
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
        let n = |c: &std::sync::atomic::AtomicUsize| c.load(Relaxed);
        eprintln!(
            "{runs} runs; the calling thread read a lead again {} times, a whole BGZF job {}, finished a cut header {}, ended a record at a cut {}",
            n(&count::REDO_LEAD),
            n(&count::REDO_ALL),
            n(&count::HEAD_AT_CUT),
            n(&count::END_AT_CUT)
        );
        for (name, c) in [
            ("REDO_LEAD", &count::REDO_LEAD),
            ("REDO_ALL", &count::REDO_ALL),
            ("HEAD_AT_CUT", &count::HEAD_AT_CUT),
            ("END_AT_CUT", &count::END_AT_CUT),
        ] {
            assert!(n(c) > 0, "{name} never happened");
        }
    }

    /// `work` on whole records, as `emit` gets them.
    fn ids(t: &[u8], threads: usize, stop_after: usize) -> Result<Vec<Vec<u8>>> {
        let mut r = Reader::new(io::Cursor::new(t.to_vec()));
        let mut out = Vec::new();
        let mut n = 0;
        fasta_pieces(
            &mut r,
            threads,
            || (),
            Vec::new,
            |_, o: &mut Vec<Vec<u8>>, p| o.extend(p.id().map(<[u8]>::to_vec)),
            |o| {
                out.extend(o);
                n += 1;
                Ok(n < stop_after)
            },
        )?;
        Ok(out)
    }

    #[test]
    fn inputs_with_no_records_or_not_fasta() {
        assert!(ids(b"", 4, usize::MAX).unwrap().is_empty());
        assert!(ids(b" \n\r\n", 4, usize::MAX).unwrap().is_empty());
        let e = ids(b"@r\nAC\n+\nII\n", 4, usize::MAX).unwrap_err();
        assert_eq!(e.to_string(), "fasta_pieces needs FASTA input, not FASTQ");
        let e = ids(b"ACGT\n", 4, usize::MAX).unwrap_err();
        assert!(e.to_string().contains("does not look like FASTA"), "{e}");
    }

    #[test]
    fn emit_stops_it_or_fails_it() {
        // records of ~1 MiB, so there are several chunks
        let mut t = Vec::new();
        for i in 0..20 {
            t.extend(format!(">r{i}\n").bytes());
            t.extend(std::iter::repeat_n(b'A', 1 << 20));
            t.push(b'\n');
        }
        let all = ids(&t, 4, usize::MAX).unwrap();
        assert_eq!(all.len(), 20);
        // one output, then no more
        let one = ids(&t, 4, 1).unwrap();
        assert!(!one.is_empty() && one.len() < 20 && all.starts_with(&one));
        let mut r = Reader::new(io::Cursor::new(t));
        let e =
            fasta_pieces(&mut r, 4, || (), || (), |_, _, _| {}, |()| bail!("no room")).unwrap_err();
        assert_eq!(e.to_string(), "no room");
    }

    #[test]
    fn genbank_comes_as_its_fasta() {
        let gb = b"LOCUS       X 8 bp DNA\nORIGIN\n        1 acgtacgt\n//\nLOCUS       Y 4 bp DNA\nORIGIN\n        1 ggcc\n//\n";
        let mut want = Vec::new();
        let mut r = Reader::new(io::Cursor::new(gb.to_vec()));
        while let Some(rec) = r.next().unwrap() {
            want.push((rec.head.to_vec(), rec.bases().to_vec()));
        }
        assert_eq!(want.len(), 2);
        let mut got: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        let mut r = Reader::new(io::Cursor::new(gb.to_vec()));
        fasta_pieces(
            &mut r,
            2,
            || (),
            Vec::new,
            |_, o: &mut Vec<(Option<Vec<u8>>, Vec<u8>)>, p| {
                o.push((p.head.map(<[u8]>::to_vec), p.bases().to_vec()))
            },
            |o| {
                for (h, b) in o {
                    match h {
                        Some(h) => got.push((h, b)),
                        None => got.last_mut().unwrap().1.extend(b),
                    }
                }
                Ok(true)
            },
        )
        .unwrap();
        assert_eq!(got, want);
    }

    #[test]
    fn piece_bases_are_lent_when_they_can_be() {
        let p = |raw: &'static [u8]| Piece {
            head: None,
            raw,
            last: false,
        };
        assert!(matches!(p(b"\nACGT\r\n").bases(), Cow::Borrowed(b"ACGT")));
        assert!(matches!(p(b"AC\nGT\n").bases(), Cow::Owned(v) if v == b"ACGT"));
        assert!(matches!(p(b"\r\n").bases(), Cow::Borrowed(b"")));
        assert_eq!(p(b"A C\tG\r\nT").seq_len(), 4);
        let h = Piece {
            head: Some(b"chr1 Homo sapiens"),
            raw: b"",
            last: true,
        };
        assert_eq!(
            (h.id(), h.desc()),
            (Some(&b"chr1"[..]), Some(&b"Homo sapiens"[..]))
        );
        assert_eq!((p(b"").id(), p(b"").desc()), (None, None));
    }
}
