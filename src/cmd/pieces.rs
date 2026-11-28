//! Parallel sequence work for `seq`, `reverse`, `translate` and `locate`.
//!
//! The reading thread cuts records into jobs of about 1 MiB of raw
//! sequence: small records whole, big ones in pieces (from the end first,
//! for reverse complements). Workers transform the pieces while the calling
//! thread writes the results in order, so even a single chromosome is
//! spread over every core, and memory stays bounded. Pieces of a mapped
//! file are not copied.

use crate::io::fasta::{Reader, Record};
use crate::par;
use anyhow::Result;
use std::ops::Range;
use std::sync::{Arc, Mutex};

/// Raw sequence bytes per job.
const JOB: usize = 1 << 20;

/// Output buffers passed from workers to the writer and back, so each
/// piece doesn't fault in fresh pages.
#[derive(Default)]
pub struct Pool(Mutex<Vec<Vec<u8>>>);

impl Pool {
    pub fn get(&self) -> Vec<u8> {
        let mut v = self.0.lock().unwrap().pop().unwrap_or_default();
        v.clear();
        v
    }

    pub fn put(&self, v: Vec<u8>) {
        let mut p = self.0.lock().unwrap();
        if p.len() < 64 {
            p.push(v);
        }
    }
}

/// A record being processed.
pub struct Meta {
    /// what `keep` returned for it
    pub head: Vec<u8>,
    pub width: usize,
    /// bases in the record
    pub len: u64,
    /// how many pieces it was cut into
    pub pieces: usize,
    /// (mapped input) where its sequence ends in the file
    end: usize,
}

pub struct Piece {
    pub meta: Arc<Meta>,
    /// position among the record's pieces, in the order they are emitted
    pub index: usize,
    /// bases of the record before this piece, in file order (`Plan::count`)
    pub base: u64,
    raw: Range<usize>,
    before: Range<usize>,
    after: Range<usize>,
}

impl Piece {
    pub fn first(&self) -> bool {
        self.index == 0
    }

    pub fn last(&self) -> bool {
        self.index + 1 == self.meta.pieces
    }
}

/// A piece's bytes, as a worker sees them.
pub struct View<'a> {
    pub piece: &'a Piece,
    /// its raw sequence (line breaks included)
    pub raw: &'a [u8],
    /// raw bytes just before and after it in the record, holding the
    /// context asked for (fewer bases at the record's ends)
    pub before: &'a [u8],
    pub after: &'a [u8],
}

#[derive(Clone, Copy, Default)]
pub struct Plan {
    /// emit a record's pieces from its end first (reverse complements)
    pub reverse: bool,
    /// bases of context wanted before and after each piece
    pub before: usize,
    pub after: usize,
    /// fill in `Piece::base` (costs a pass over the sequence when reading)
    pub count: bool,
}

enum Data {
    Map(Arc<memmap2::Mmap>),
    Own(Vec<u8>),
}

struct Job {
    data: Data,
    pieces: Vec<Piece>,
}

/// Index in `raw` where the last `bases` bases before `at` start (or 0).
fn back(raw: &[u8], at: usize, bases: usize) -> usize {
    let (mut i, mut n) = (at, 0);
    while i > 0 && n < bases {
        i -= 1;
        n += (raw[i] != b'\n' && raw[i] != b'\r') as usize;
    }
    i
}

/// Index in `raw` just past the first `bases` bases from `at` (or the end).
fn fwd(raw: &[u8], at: usize, bases: usize) -> usize {
    let (mut i, mut n) = (at, 0);
    while i < raw.len() && n < bases {
        n += (raw[i] != b'\n' && raw[i] != b'\r') as usize;
        i += 1;
    }
    i
}

/// The record being cut up: its sequence span, and its pieces (raw range
/// and bases before it) in emit order.
struct Cutting {
    meta: Arc<Meta>,
    seq: Range<usize>,
    pieces: Vec<(Range<usize>, u64)>,
    next: usize,
}

/// Runs `work` on every piece of every record `keep` accepts (it returns
/// the record's output header and line width, or None to skip it), on
/// `threads` workers, then `emit` on each result in order.
pub fn run<S, O, K, N, W, E>(
    r: &mut Reader,
    threads: usize,
    plan: Plan,
    mut keep: K,
    init: N,
    work: W,
    mut emit: E,
) -> Result<()>
where
    O: Send,
    K: FnMut(&Record) -> Option<(Vec<u8>, usize)> + Send,
    N: Fn() -> S + Sync,
    W: Fn(&mut S, &View) -> O + Sync,
    E: FnMut(&Piece, O) -> Result<()>,
{
    let map = r.share_map();
    if plan.count {
        r.count_windows(JOB);
    }
    let mapped = map.clone();
    let mut cur: Option<Cutting> = None;
    let produce = move || -> Result<Option<Job>> {
        let mut job = Job {
            data: match &map {
                Some(m) => Data::Map(Arc::clone(m)),
                None => Data::Own(Vec::new()),
            },
            pieces: Vec::new(),
        };
        let mut bytes = 0;
        loop {
            if let Some(c) = &mut cur {
                let d = r.data();
                let rec = &d[c.seq.clone()];
                while c.next < c.pieces.len()
                    && (job.pieces.is_empty() || bytes + c.pieces[c.next].0.len() <= JOB)
                {
                    let (raw, base) = c.pieces[c.next].clone();
                    let s0 = c.seq.start;
                    let b = s0 + back(rec, raw.start - s0, plan.before);
                    let a = s0 + fwd(rec, raw.end - s0, plan.after);
                    let (raw, before, after) = match &mut job.data {
                        Data::Map(_) => (raw.clone(), b..raw.start, raw.end..a),
                        Data::Own(v) => {
                            // copy context + piece; ranges into the copy
                            let o = v.len();
                            v.extend_from_slice(&d[b..a]);
                            let rs = o + raw.start - b;
                            let re = rs + raw.len();
                            (rs..re, o..rs, re..o + a - b)
                        }
                    };
                    bytes += raw.len() + 64;
                    job.pieces.push(Piece {
                        meta: Arc::clone(&c.meta),
                        index: c.next,
                        base,
                        raw,
                        before,
                        after,
                    });
                    c.next += 1;
                }
                if c.next < c.pieces.len() {
                    return Ok(Some(job));
                }
                cur = None;
                if bytes >= JOB {
                    return Ok(Some(job));
                }
            }
            let Some(sp) = r.next_span()? else {
                return Ok((!job.pieces.is_empty()).then_some(job));
            };
            let rec = r.record(&sp);
            let Some((head, width)) = keep(&rec) else {
                continue;
            };
            let s = sp.seq.clone();
            let mut pieces = Vec::with_capacity(s.len() / JOB + 1);
            let (mut a, mut base) = (s.start, 0u64);
            for w in 0.. {
                let b = (a + JOB).min(s.end);
                pieces.push((a..b, base));
                if plan.count {
                    // line breaks per JOB window, counted while reading
                    base += (b - a - r.windows()[w]) as u64;
                }
                if b == s.end {
                    break;
                }
                a = b;
            }
            if plan.reverse {
                pieces.reverse();
            }
            cur = Some(Cutting {
                meta: Arc::new(Meta {
                    head,
                    width,
                    len: rec.seq_len() as u64,
                    pieces: pieces.len(),
                    end: s.end,
                }),
                seq: s,
                pieces,
                next: 0,
            });
        }
    };
    let mut released = 0usize;
    par::ordered(
        threads,
        produce,
        init,
        |st, job: Job| {
            let d: &[u8] = match &job.data {
                Data::Map(m) => m,
                Data::Own(v) => v,
            };
            let out: Vec<O> = job
                .pieces
                .iter()
                .map(|p| {
                    let v = View {
                        piece: p,
                        raw: &d[p.raw.clone()],
                        before: &d[p.before.clone()],
                        after: &d[p.after.clone()],
                    };
                    work(st, &v)
                })
                .collect();
            (job.pieces, out)
        },
        |(pieces, out)| {
            for (p, o) in pieces.iter().zip(out) {
                emit(p, o)?;
                // a finished record's pages are no longer needed
                if let (Some(m), true) = (&mapped, p.last()) {
                    let upto = p.meta.end & !4095;
                    if upto > released {
                        #[cfg(unix)]
                        // Safety: read-only file-backed map; nothing reads
                        // before the end of a finished record again.
                        unsafe {
                            let _ = m.unchecked_advise_range(
                                memmap2::UncheckedAdvice::DontNeed,
                                released,
                                upto - released,
                            );
                        }
                        #[cfg(not(unix))]
                        let _ = m;
                        released = upto;
                    }
                }
            }
            Ok(())
        },
    )
}

/// A batch of FASTQ records copied out of the reader: header, sequence and
/// quality of each.
#[derive(Default)]
pub struct Batch {
    data: Vec<u8>,
    recs: Vec<[usize; 4]>,
}

impl Batch {
    pub fn records(&self) -> impl Iterator<Item = (&[u8], &[u8], &[u8])> + '_ {
        self.recs
            .iter()
            .map(|&[a, b, c, d]| (&self.data[a..b], &self.data[b..c], &self.data[c..d]))
    }
}

/// Runs `work` on batches of about a job's worth of FASTQ records from `r`
/// on `threads` workers, then `emit` on each result in order.
pub fn fastq_batches<S, O, N, W, E>(
    r: &mut Reader,
    threads: usize,
    init: N,
    work: W,
    emit: E,
) -> Result<()>
where
    O: Send,
    N: Fn() -> S + Sync,
    W: Fn(&mut S, &Batch) -> O + Sync,
    E: FnMut(O) -> Result<()>,
{
    par::ordered(
        threads,
        move || -> Result<Option<Batch>> {
            let mut b = Batch::default();
            while b.data.len() < JOB {
                let Some(rec) = r.next()? else { break };
                let a = b.data.len();
                b.data.extend_from_slice(rec.head);
                let s = b.data.len();
                b.data.extend_from_slice(rec.seq);
                let q = b.data.len();
                b.data.extend_from_slice(rec.qual.unwrap_or_default());
                b.recs.push([a, s, q, b.data.len()]);
            }
            Ok((!b.recs.is_empty()).then_some(b))
        },
        init,
        |st, b| work(st, &b),
        emit,
    )
}

/// Appends a piece's bases, wrapped as `Out::fasta` would wrap the whole
/// record: `offset` is the output position of its first base, `total` the
/// record's length; the last piece also ends the last line.
pub fn wrap_piece(
    dst: &mut Vec<u8>,
    mut s: &[u8],
    width: usize,
    offset: u64,
    total: u64,
    last: bool,
) {
    dst.reserve(s.len() + s.len() / width.max(1) + 2);
    if width > 0 {
        let mut col = (offset % width as u64) as usize;
        while !s.is_empty() {
            let take = (width - col).min(s.len());
            dst.extend_from_slice(&s[..take]);
            s = &s[take..];
            col += take;
            if col == width {
                dst.push(b'\n');
                col = 0;
            }
        }
        if last && total % width as u64 != 0 {
            dst.push(b'\n');
        }
    } else {
        dst.extend_from_slice(s);
        if last && total > 0 {
            dst.push(b'\n');
        }
    }
}

/// Appends `>head`, then `seq` wrapped at `width` (0 = one line): the bytes
/// `Out::fasta` writes.
pub fn fasta_into(dst: &mut Vec<u8>, head: &[u8], seq: &[u8], width: usize) {
    dst.reserve(head.len() + seq.len() + seq.len() / width.max(1) + 3);
    dst.push(b'>');
    dst.extend_from_slice(head);
    dst.push(b'\n');
    if seq.is_empty() {
        return;
    }
    if width == 0 {
        dst.extend_from_slice(seq);
        dst.push(b'\n');
        return;
    }
    for line in seq.chunks(width) {
        dst.extend_from_slice(line);
        dst.push(b'\n');
    }
}

/// Appends a FASTQ record.
pub fn fastq_into(dst: &mut Vec<u8>, head: &[u8], seq: &[u8], qual: &[u8]) {
    dst.push(b'@');
    dst.extend_from_slice(head);
    dst.push(b'\n');
    dst.extend_from_slice(seq);
    dst.extend_from_slice(b"\n+\n");
    dst.extend_from_slice(qual);
    dst.push(b'\n');
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn context_bounds() {
        let raw = b"AC\nGT\r\nA";
        assert_eq!(back(raw, 3, 2), 0);
        assert_eq!(back(raw, 7, 2), 3);
        assert_eq!(back(raw, 3, 9), 0);
        assert_eq!(fwd(raw, 2, 2), 5);
        assert_eq!(fwd(raw, 5, 9), 8);
    }
}
