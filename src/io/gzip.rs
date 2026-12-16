//! Plain (non-BGZF) gzip files, decoded on several threads.
//!
//! The file is cut into chunks of [`CHUNK`] compressed bytes. A thread
//! takes each chunk but the first, finds the first bit in it where a deflate
//! block could start ([`Inflater::find`]) and decodes from there with the
//! 32 KiB before it unknown, as markers ([`super::inflate`]), until the
//! first such block start in the next chunk. Meanwhile the decoding proper
//! runs in order: it decodes the first chunk itself, and at each later
//! chunk, where it has got to must be exactly where that chunk's thread
//! began. If it is, the chunk is used: the 32 KiB it ends with become the
//! next chunk's window (only those markers are replaced here), and another
//! thread replaces the rest. If not (the thread guessed wrong, or found
//! nothing), the chunk is decoded here, in order, after all. Output is
//! therefore always what one decoder reading from the start produces; it
//! is put back in order, and every member's CRC-32 and length are checked
//! as gzip does.
//!
//! One thread decodes the same way without the guessing: this decoder beats
//! zlib's on its own, so it is used for files whatever the thread count.
//! Stdin still goes through `flate2`.

use super::inflate::{Inflater, WINDOW};
use super::progress::Counter;
use anyhow::{bail, Result};
use std::collections::{BTreeMap, VecDeque};
use std::io::{self, Read};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::mpsc::{channel, sync_channel, Receiver, Sender, SyncSender};
use std::sync::{Arc, Mutex};
use std::thread;

/// Compressed bytes per chunk: 1.5-2.5 MB of sequence or reads each (small
/// in tests, so that small files have many chunks). Bigger chunks hold more
/// memory, and the markers of FASTQ often last a whole chunk, at two bytes
/// each.
#[cfg(not(test))]
const CHUNK: usize = 1 << 19;
#[cfg(test)]
const CHUNK: usize = 1 << 16;
/// Output handed on at a time when decoding in order.
const PIECE: usize = 4 << 20;
/// Most threads a file is decoded on.
const MAX_THREADS: usize = 16;
/// Most output a guessed chunk may make (corrupt guesses can make lots);
/// a chunk that really makes more is decoded in order instead.
const SPEC_LIMIT: usize = 64 * CHUNK;

/// Decoded bytes, from an offset.
type Piece = io::Result<(Vec<u8>, usize)>;

fn other(e: anyhow::Error) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("{e:#}"))
}

/// How the chunks of a file were decoded.
#[derive(Default)]
pub(crate) struct Stats {
    /// decoded by a thread from where the decoding in order got to
    pub taken: AtomicUsize,
    /// decoded in order (the thread's guess was wrong, or it found nothing)
    pub in_order: AtomicUsize,
    /// passed over by the decoding in order (a block spanned the chunk)
    pub skipped: AtomicUsize,
}

/// Compressed data to decode: a map of a file, whose pages are let go once
/// decoded (so that a big file doesn't stay resident), or bytes in memory.
pub(crate) trait Source: AsRef<[u8]> + Send + Sync + 'static {
    /// Bytes `from..to` won't be read again.
    fn done_with(&self, _from: usize, _to: usize) {}
}

impl Source for memmap2::Mmap {
    fn done_with(&self, from: usize, to: usize) {
        #[cfg(unix)]
        // Safety: a read-only file-backed map; a page dropped is read again
        // from the page cache if it is touched again
        unsafe {
            let _ =
                self.unchecked_advise_range(memmap2::UncheckedAdvice::DontNeed, from, to - from);
        }
        #[cfg(not(unix))]
        let _ = (from, to);
    }
}

impl Source for Vec<u8> {}

/// Lets go of the compressed bytes before an offset, once, and counts them
/// as read.
struct Done<'a> {
    src: &'a dyn Source,
    upto: Mutex<usize>,
    progress: Option<Counter>,
}

impl Done<'_> {
    fn before(&self, to: usize) {
        let mut u = self.upto.lock().unwrap();
        if to > *u {
            self.src.done_with(*u, to);
            *u = to;
            if let Some(c) = &self.progress {
                c.reach(to as u64);
            }
        }
    }
}

/// Buffers handed back for reuse, so that each chunk's output doesn't cost
/// fresh pages (and the faults of touching them).
struct Pool {
    bytes: Mutex<Vec<Vec<u8>>>,
    syms: Mutex<Vec<Vec<u16>>>,
    /// how many of each kind are kept
    keep: usize,
    /// the most output a chunk has made, to size buffers by
    expect: AtomicUsize,
}

impl Pool {
    fn new(keep: usize) -> Self {
        Pool {
            bytes: Mutex::new(Vec::new()),
            syms: Mutex::new(Vec::new()),
            keep,
            expect: AtomicUsize::new(0),
        }
    }

    /// Room for a chunk's output, judging by those before it.
    fn room(&self) -> usize {
        let e = self.expect.load(Ordering::Relaxed);
        if e == 0 {
            4 * CHUNK
        } else {
            e + e / 8
        }
    }

    fn bytes(&self, cap: usize) -> Vec<u8> {
        let mut v = self.bytes.lock().unwrap().pop().unwrap_or_default();
        v.clear();
        v.reserve(cap);
        v
    }

    fn syms(&self, cap: usize) -> Vec<u16> {
        let mut v = self.syms.lock().unwrap().pop().unwrap_or_default();
        v.clear();
        v.reserve(cap);
        v
    }

    fn put_bytes(&self, v: Vec<u8>) {
        let mut p = self.bytes.lock().unwrap();
        if p.len() < self.keep && v.capacity() > 0 {
            p.push(v);
        }
    }

    fn put_syms(&self, v: Vec<u16>) {
        let mut p = self.syms.lock().unwrap();
        if p.len() < self.keep && v.capacity() > 0 {
            p.push(v);
        }
    }
}

/// The decoded stream of a gzip file in memory (a map): a [`Read`].
pub(crate) struct GzReader {
    rx: Receiver<Piece>,
    cur: Vec<u8>,
    pos: usize,
    done: bool,
    pool: Arc<Pool>,
    #[allow(dead_code)]
    stats: Arc<Stats>,
}

impl GzReader {
    /// Decodes `data` (one or more gzip members) on `threads` threads, in
    /// the background.
    #[cfg(test)]
    pub(crate) fn new<D: Source>(data: D, threads: usize) -> Self {
        Self::counted(data, threads, None)
    }

    /// As `new`, reporting how far through `data` the decoding has got.
    pub(crate) fn counted<D: Source>(data: D, threads: usize, progress: Option<Counter>) -> Self {
        let (tx, rx) = sync_channel(4);
        let data = Arc::new(data);
        let stats = Arc::new(Stats::default());
        let st = Arc::clone(&stats);
        // enough to reuse what the threads and the reader hand back
        let pool = Arc::new(Pool::new(threads.div_ceil(2).clamp(4, 8)));
        let pl = Arc::clone(&pool);
        thread::spawn(move || {
            let d: &[u8] = (*data).as_ref();
            let done = Done {
                src: &*data,
                upto: Mutex::new(0),
                progress,
            };
            let res = if threads <= 1 || d.len() < 4 * CHUNK {
                let mut check = Checker::default();
                let mut emit = |p: Part| match p {
                    Part::Bytes { data, from, ends } => {
                        check.bytes(&data, from, &ends)?;
                        send(&tx, data, from)
                    }
                    _ => Ok(()),
                };
                Window::default()
                    .known(d, 0, u64::MAX, &pl, &done, &mut emit)
                    .map(|_| ())
            } else {
                parallel(&data, threads, &tx, &st, &pl, &done)
            };
            match res {
                Ok(()) => {
                    if let Some(c) = &done.progress {
                        c.reach(d.len() as u64);
                    }
                }
                Err(e) => {
                    let _ = tx.send(Err(other(e)));
                }
            }
        });
        GzReader {
            rx,
            cur: Vec::new(),
            pos: 0,
            done: false,
            pool,
            stats,
        }
    }
}

impl Read for GzReader {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        while self.pos == self.cur.len() {
            if self.done {
                return Ok(0);
            }
            match self.rx.recv() {
                Ok(Ok((v, from))) => {
                    let old = std::mem::replace(&mut self.cur, v);
                    self.pool.put_bytes(old);
                    self.pos = from;
                }
                Ok(Err(e)) => {
                    self.done = true;
                    return Err(e);
                }
                Err(_) => {
                    self.done = true;
                    return Ok(0);
                }
            }
        }
        let n = out.len().min(self.cur.len() - self.pos);
        out[..n].copy_from_slice(&self.cur[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

fn send(tx: &SyncSender<Piece>, data: Vec<u8>, from: usize) -> Result<()> {
    if from < data.len() && tx.send(Ok((data, from))).is_err() {
        bail!("the reader has gone");
    }
    Ok(())
}

/// Output on its way, a chunk at a time.
enum Part {
    /// `data[from..]`, with the members that end in it: where (an index
    /// into `data`) and their trailers (CRC-32, length)
    Bytes {
        data: Vec<u8>,
        from: usize,
        ends: Vec<(usize, (u32, u32))>,
    },
    /// the chunk is done
    End,
    /// decoding failed here
    Fail(String),
}

/// Checks each member's CRC-32 and length as its bytes go past.
#[derive(Default)]
struct Checker {
    crc: libdeflater::Crc,
    len: u64,
}

impl Checker {
    fn bytes(&mut self, data: &[u8], from: usize, ends: &[(usize, (u32, u32))]) -> Result<()> {
        let mut at = from;
        for &(e, (crc, isize)) in ends {
            self.crc.update(&data[at..e]);
            self.len += (e - at) as u64;
            if self.crc.sum() != crc || self.len as u32 != isize {
                bail!("gzip member's CRC or length doesn't match its contents (corrupt input)");
            }
            *self = Checker::default();
            at = e;
        }
        self.crc.update(&data[at..]);
        self.len += (data.len() - at) as u64;
        Ok(())
    }
}

/// Where the decoding in order has got to: the output's last 32 KiB, and
/// how many of those bytes are in the current member (a copy may reach no
/// further back).
#[derive(Default)]
struct Window {
    bytes: Arc<Vec<u8>>,
    hist: usize,
}

impl Window {
    /// Decodes in order from bit `bit` (a block start, or 0: the file's
    /// start) to the first block start at or after bit `target`, handing the
    /// output to `emit`. Returns that start, or None at the end.
    fn known(
        &mut self,
        data: &[u8],
        bit: u64,
        target: u64,
        pool: &Pool,
        done: &Done,
        emit: &mut dyn FnMut(Part) -> Result<()>,
    ) -> Result<Option<u64>> {
        let mut inf = Inflater::new(data, bit);
        let mut out = pool.bytes(PIECE + WINDOW + (1 << 16));
        out.extend_from_slice(&self.bytes);
        // out[..sent] has been handed on (or is the window)
        let mut sent = out.len();
        let mut floor = out.len() - self.hist;
        let mut ends = Vec::new();
        let mut header = bit == 0;
        let end = loop {
            if header {
                // this decoder's position is known, so bytes that aren't a
                // member really are the end (gzip warns and stops there)
                match inf.member_header() {
                    Ok(true) => {}
                    Ok(false) => break None,
                    Err(e) => match e.downcast_ref::<super::inflate::Trailing>() {
                        Some(t) => {
                            super::inflate::warn_trailing(t.0 as u64);
                            break None;
                        }
                        None => return Err(e),
                    },
                }
                header = false;
                floor = out.len();
            }
            if let Some(here) = inf.stop_at(target) {
                break Some(here);
            }
            if inf.block(&mut out, floor)? {
                ends.push((out.len(), inf.trailer()?));
                header = true;
            }
            if out.len() - sent >= PIECE {
                // hand it on, keeping the window
                let keep = out.len().min(WINDOW);
                let mut next = pool.bytes(PIECE + WINDOW + (1 << 16));
                next.extend_from_slice(&out[out.len() - keep..]);
                floor = floor.saturating_sub(out.len() - keep);
                let ends = std::mem::take(&mut ends);
                emit(Part::Bytes {
                    data: out,
                    from: sent,
                    ends,
                })?;
                out = next;
                sent = keep;
                // (the decoder reads at most 8 bytes ahead)
                done.before((inf.bitpos() / 8).saturating_sub(64) as usize);
            }
        };
        let tail = &out[out.len().saturating_sub(WINDOW)..];
        self.hist = (out.len() - floor).min(tail.len());
        self.bytes = Arc::new(tail.to_vec());
        emit(Part::Bytes {
            data: out,
            from: sent,
            ends,
        })?;
        Ok(end)
    }

    /// Takes a chunk decoded from where the decoding has got to: moves the
    /// window to the chunk's end, replacing only the markers that needs,
    /// and returns where the chunk ended and the work of replacing the rest.
    fn take(&mut self, chunk: usize, s: Spec, pool: &Arc<Pool>) -> Result<(Option<u64>, Fill)> {
        let lo = WINDOW - self.hist;
        let plain = &s.bytes[s.from.min(s.bytes.len())..];
        let total = s.marks.len() + plain.len();
        pool.expect.fetch_max(total, Ordering::Relaxed);
        let next = if plain.len() >= WINDOW {
            plain[plain.len() - WINDOW..].to_vec()
        } else {
            let mut v = Vec::with_capacity(WINDOW);
            if total < WINDOW {
                let k = (WINDOW - total).min(self.bytes.len());
                v.extend_from_slice(&self.bytes[self.bytes.len() - k..]);
            }
            let need = (WINDOW - plain.len()).min(s.marks.len());
            fill(&s.marks[s.marks.len() - need..], &self.bytes, lo, &mut v)?;
            v.extend_from_slice(plain);
            v
        };
        self.hist = match s.members.last() {
            Some(&(e, _)) => (total - e).min(next.len()),
            None => (self.hist + total).min(next.len()),
        };
        let job = Fill {
            pool: Arc::clone(pool),
            chunk,
            win: std::mem::replace(&mut self.bytes, Arc::new(next)),
            lo,
            spec: s,
        };
        Ok((job.spec.end, job))
    }
}

/// Replaces the markers in `marks` from `win` (the 32 KiB before them, or
/// all there was), appending the bytes to `out`. A marker below `lo` would
/// copy from before the member: corrupt input.
fn fill(marks: &[u16], win: &[u8], lo: usize, out: &mut Vec<u8>) -> Result<()> {
    let pad = WINDOW - win.len();
    let lo = lo.max(pad);
    if lo > 0 && marks.iter().any(|&v| v >= 256 && (v as usize) < 256 + lo) {
        bail!("invalid distance too far back (corrupt gzip input)");
    }
    let mut lut = vec![0u8; 256 + WINDOW];
    for (v, b) in lut[..256].iter_mut().enumerate() {
        *b = v as u8;
    }
    lut[256 + pad..].copy_from_slice(win);
    out.reserve(marks.len());
    out.extend(marks.iter().map(|&v| lut[v as usize]));
    Ok(())
}

/// Replacing a chunk's markers, once its window is known.
struct Fill {
    pool: Arc<Pool>,
    chunk: usize,
    win: Arc<Vec<u8>>,
    lo: usize,
    spec: Spec,
}

impl Fill {
    /// The chunk's parts: its markers replaced, then the rest.
    fn run(self) -> Vec<Part> {
        let s = self.spec;
        let mut head = self.pool.bytes(s.marks.len());
        let r = fill(&s.marks, &self.win, self.lo, &mut head);
        self.pool.put_syms(s.marks);
        if let Err(e) = r {
            return vec![Part::Fail(format!("{e:#}"))];
        }
        let h = head.len();
        let (mut a, mut b) = (Vec::new(), Vec::new());
        for &(e, t) in &s.members {
            if e <= h {
                a.push((e, t));
            } else {
                b.push((s.from + e - h, t));
            }
        }
        vec![
            Part::Bytes {
                data: head,
                from: 0,
                ends: a,
            },
            Part::Bytes {
                data: s.bytes,
                from: s.from,
                ends: b,
            },
            Part::End,
        ]
    }
}

/// Whether decoding from bit `a` is decoding from bit `b`: the same bit,
/// or two bits in the zeros before a stored block's lengths (its header is
/// three zero bits and its padding zeros too, so a guess can start a bit or
/// two before the real header and read the same block).
fn same_start(d: &[u8], a: u64, b: u64) -> bool {
    let zeros = |x: u64, n: u64| {
        let at = (x / 8) as usize;
        let w = d
            .get(at..at + 2)
            .map_or(1, |w| u16::from_le_bytes([w[0], w[1]]) as u64);
        (w >> (x % 8)) & ((1 << n) - 1) == 0
    };
    let stored = |x: u64| {
        let pad = (8 - (x + 3) % 8) % 8;
        zeros(x, 3 + pad)
    };
    a == b || (stored(a) && stored(b) && (a + 3).div_ceil(8) == (b + 3).div_ceil(8))
}

/// A chunk decoded from a guessed block start.
struct Spec {
    /// the bit it started at
    start: u64,
    /// the first block start at or after the next chunk's start; None if
    /// the data ended first
    end: Option<u64>,
    /// output decoded with markers (the 32 KiB before `start` unknown)
    marks: Vec<u16>,
    /// then output with no markers left, from `from`
    bytes: Vec<u8>,
    from: usize,
    /// members that ended: where in the output, and their trailers
    members: Vec<(usize, (u32, u32))>,
}

enum Guess {
    /// decoding failed: not a block start after all
    Wrong,
    /// too much output: leave it to the decoding in order
    Big,
}

/// Decodes from `start` with an unknown window to the first block start at
/// or after `target`.
fn guess(inf: &mut Inflater, start: u64, target: u64, pool: &Pool) -> Result<Spec, Guess> {
    let mut m = pool.syms(pool.room() + WINDOW);
    let mut bytes = pool.bytes(0);
    let r = guess_into(inf, start, target, &mut m, &mut bytes, pool.room());
    match r {
        Ok((end, from, members)) => {
            m.drain(..WINDOW);
            Ok(Spec {
                start,
                end,
                marks: m,
                bytes,
                from,
                members,
            })
        }
        Err(e) => {
            pool.put_syms(m);
            pool.put_bytes(bytes);
            Err(e)
        }
    }
}

/// A chunk's end, where its plain output starts, and its member ends.
type Guessed = (Option<u64>, usize, Vec<(usize, (u32, u32))>);

fn guess_into(
    inf: &mut Inflater,
    start: u64,
    target: u64,
    m: &mut Vec<u16>,
    bytes: &mut Vec<u8>,
    room: usize,
) -> Result<Guessed, Guess> {
    inf.seek(start);
    let w = |_| Guess::Wrong;
    m.extend((0..WINDOW as u16).map(|i| 256 + i));
    let mut floor = 0;
    let mut members = Vec::new();
    let mut end = None;
    let mut known = false;
    // with markers, until the last 32 KiB has none (then none can follow)
    loop {
        if let Some(here) = inf.stop_at(target) {
            end = Some(here);
            break;
        }
        if inf.block(m, floor).map_err(w)? {
            members.push((m.len() - WINDOW, inf.trailer().map_err(w)?));
            if !inf.member_header().map_err(w)? {
                break;
            }
            floor = m.len();
        }
        if m.len() > SPEC_LIMIT {
            return Err(Guess::Big);
        }
        if m.len() >= 2 * WINDOW && m[m.len() - WINDOW..].iter().all(|&v| v < 256) {
            known = true;
            break;
        }
    }
    let from = if known { WINDOW } else { 0 };
    if known {
        bytes.reserve(room + WINDOW);
        bytes.extend(m[m.len() - WINDOW..].iter().map(|&v| v as u8));
        let mut floor = floor.saturating_sub(m.len() - WINDOW);
        // output before `bytes[WINDOW]`
        let done = m.len() - WINDOW - WINDOW;
        loop {
            if let Some(here) = inf.stop_at(target) {
                end = Some(here);
                break;
            }
            if inf.block(bytes, floor).map_err(w)? {
                members.push((done + bytes.len(), inf.trailer().map_err(w)?));
                if !inf.member_header().map_err(w)? {
                    break;
                }
                floor = bytes.len();
            }
            if done + bytes.len() > SPEC_LIMIT {
                return Err(Guess::Big);
            }
        }
    }
    Ok((end, from, members))
}

/// Finds a block start in `lo..hi` that decodes to `target`.
fn speculate(data: &[u8], lo: u64, hi: u64, target: u64, pool: &Pool) -> Option<Spec> {
    let mut finder = Inflater::new(data, 0);
    let mut inf = Inflater::new(data, 0);
    let mut at = lo;
    while let Some(b) = finder.find(at, hi) {
        match guess(&mut inf, b, target, pool) {
            Ok(s) => return Some(s),
            Err(Guess::Big) => return None,
            Err(Guess::Wrong) => at = b + 1,
        }
    }
    None
}

/// Puts parts back in chunk order, checks the members and hands the bytes
/// to the reader.
fn sink(rx: Receiver<(usize, Part)>, tx: SyncSender<Piece>, credit: SyncSender<()>) {
    let mut next = 0;
    let mut held: BTreeMap<usize, VecDeque<Part>> = BTreeMap::new();
    let mut check = Checker::default();
    while let Ok((c, p)) = rx.recv() {
        held.entry(c).or_default().push_back(p);
        while let Some(q) = held.get_mut(&next) {
            let Some(p) = q.pop_front() else { break };
            match p {
                Part::End => {
                    held.remove(&next);
                    next += 1;
                    // another chunk may be started
                    let _ = credit.try_send(());
                }
                Part::Bytes { data, from, ends } => {
                    let r = check
                        .bytes(&data, from, &ends)
                        .and_then(|_| send(&tx, data, from));
                    if let Err(e) = r {
                        let _ = tx.send(Err(other(e)));
                        return;
                    }
                }
                Part::Fail(e) => {
                    let _ = tx.send(Err(io::Error::new(io::ErrorKind::InvalidData, e)));
                    return;
                }
            }
        }
    }
}

fn parallel(
    data: &Arc<impl AsRef<[u8]> + Send + Sync + 'static>,
    threads: usize,
    tx: &SyncSender<Piece>,
    stats: &Stats,
    pool: &Arc<Pool>,
    done: &Done,
) -> Result<()> {
    let d: &[u8] = (**data).as_ref();
    let n = d.len().div_ceil(CHUNK);
    let start = |i: usize| (i * CHUNK).min(d.len()) as u64 * 8;
    let target = |i: usize| if i + 1 < n { start(i + 1) } else { u64::MAX };
    // past 16 threads decoding hardly gets faster, and each holds chunks;
    // replacing markers is light work
    let threads = threads.min(MAX_THREADS);
    let fillers = threads.div_ceil(2);
    // at most `ahead` chunks guessed beyond the one in hand
    let ahead = threads.max(2);
    let (guess_tx, guess_rx) = sync_channel::<usize>(n);
    let (res_tx, res_rx) = sync_channel::<(usize, Option<Spec>)>(ahead + 1);
    let guess_rx = Arc::new(Mutex::new(guess_rx));
    for _ in 0..threads {
        let (rx, res_tx, data) = (Arc::clone(&guess_rx), res_tx.clone(), Arc::clone(data));
        let pool = Arc::clone(pool);
        thread::spawn(move || {
            let d: &[u8] = (*data).as_ref();
            let n = d.len().div_ceil(CHUNK);
            loop {
                let job = { rx.lock().unwrap().recv() };
                let Ok(i) = job else { break };
                let lo = (i * CHUNK) as u64 * 8;
                let hi = ((i + 1) * CHUNK).min(d.len()) as u64 * 8;
                let t = if i + 1 < n { hi } else { u64::MAX };
                if res_tx.send((i, speculate(d, lo, hi, t, &pool))).is_err() {
                    break;
                }
            }
        });
    }
    drop(res_tx);
    // the output, put back in order
    let (part_tx, part_rx): (Sender<(usize, Part)>, _) = channel();
    let out = tx.clone();
    // a chunk is taken up only when the reader has had the one `ahead`
    // before it, so a slow reader holds back the decoding
    let window = ahead;
    let (credit_tx, credit_rx) = sync_channel::<()>(window);
    for _ in 0..window {
        let _ = credit_tx.send(());
    }
    thread::spawn(move || sink(part_rx, out, credit_tx));
    // replacing markers
    let (fill_tx, fill_rx) = sync_channel::<Fill>(fillers);
    let fill_rx = Arc::new(Mutex::new(fill_rx));
    for _ in 0..fillers {
        let (rx, part_tx) = (Arc::clone(&fill_rx), part_tx.clone());
        thread::spawn(move || loop {
            let job = { rx.lock().unwrap().recv() };
            let Ok(f) = job else { break };
            let c = f.chunk;
            for p in f.run() {
                if part_tx.send((c, p)).is_err() {
                    return;
                }
            }
        });
    }
    for i in 1..n.min(ahead + 1) {
        let _ = guess_tx.send(i);
    }
    let mut cur = 0;
    let res = (|| -> Result<()> {
        let mut win = Window::default();
        let emit = |c: usize| {
            let t = part_tx.clone();
            move |p: Part| -> Result<()> {
                if t.send((c, p)).is_err() {
                    bail!("the reader has gone");
                }
                Ok(())
            }
        };
        let credit = || -> Result<()> {
            if credit_rx.recv().is_err() {
                bail!("the reader has gone");
            }
            Ok(())
        };
        credit()?;
        let mut at = win.known(d, 0, target(0), pool, done, &mut emit(0))?;
        emit(0)(Part::End)?;
        let mut pending: BTreeMap<usize, Option<Spec>> = BTreeMap::new();
        for i in 1..n {
            cur = i;
            credit()?;
            // nothing before the chunk in hand is read again
            done.before((i * CHUNK).saturating_sub(64));
            if i + ahead < n {
                let _ = guess_tx.send(i + ahead);
            }
            let spec = loop {
                if let Some(s) = pending.remove(&i) {
                    break s;
                }
                match res_rx.recv() {
                    Ok((j, s)) => {
                        pending.insert(j, s);
                    }
                    Err(_) => bail!("a gzip decoding thread failed"),
                }
            };
            let Some(b) = at else { break };
            if b >= target(i) {
                // the decoding in order passed this chunk already
                stats.skipped.fetch_add(1, Ordering::Relaxed);
                emit(i)(Part::End)?;
                continue;
            }
            at = match spec {
                Some(s) if same_start(d, s.start, b) => {
                    stats.taken.fetch_add(1, Ordering::Relaxed);
                    let (end, job) = win.take(i, s, pool)?;
                    if fill_tx.send(job).is_err() {
                        bail!("a gzip decoding thread failed");
                    }
                    end
                }
                _ => {
                    stats.in_order.fetch_add(1, Ordering::Relaxed);
                    let end = win.known(d, b, target(i), pool, done, &mut emit(i))?;
                    emit(i)(Part::End)?;
                    end
                }
            };
        }
        if at.is_some() {
            bail!("gzip decoding stopped before the end (internal error)");
        }
        Ok(())
    })();
    if let Err(e) = res {
        // reported in order, after the output before it
        let _ = part_tx.send((cur, Part::Fail(format!("{e:#}"))));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::inflate::tests::sequence;
    use std::io::Write;

    fn gz(data: &[u8], level: u32) -> Vec<u8> {
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(level));
        e.write_all(data).unwrap();
        e.finish().unwrap()
    }

    fn read(z: Vec<u8>, threads: usize) -> io::Result<Vec<u8>> {
        Ok(read_stats(z, threads)?.0)
    }

    /// The output, and how many chunks were taken from the threads' guesses
    /// and how many decoded in order.
    fn read_stats(z: Vec<u8>, threads: usize) -> io::Result<(Vec<u8>, usize, usize)> {
        let mut out = Vec::new();
        let mut r = GzReader::new(z, threads);
        r.read_to_end(&mut out)?;
        let s = &r.stats;
        let g = |a: &AtomicUsize| a.load(Ordering::Relaxed);
        Ok((out, g(&s.taken), g(&s.in_order)))
    }

    #[test]
    fn any_threads_give_the_same_bytes() {
        let data = sequence(4_000_000, 5);
        for level in [1, 6, 9] {
            let z = gz(&data, level);
            assert!(z.len() > 4 * CHUNK, "{} bytes", z.len());
            for threads in [1, 2, 3, 8] {
                let (got, taken, in_order) = read_stats(z.clone(), threads).unwrap();
                assert!(got == data, "level {level}, {threads} threads");
                // the threads' guesses are used, and rarely wrong (zlib-rs's
                // level 1 writes fixed-code blocks, which aren't searched
                // for; chunks inside one block are passed over)
                let n = z.len().div_ceil(CHUNK);
                let ok = threads == 1 || level == 1 || (taken > n / 2 && in_order * 4 <= n);
                assert!(
                    ok,
                    "level {level}, {threads} threads: {taken} of {n} taken, {in_order} in order"
                );
            }
        }
    }

    /// One member, flushed every `piece` bytes as pigz does: sync flushes
    /// write empty stored blocks, partial ones empty fixed-code blocks.
    fn flushed(data: &[u8], piece: usize, flush: flate2::FlushCompress) -> Vec<u8> {
        use flate2::{Compress, FlushCompress, Status};
        let mut c = Compress::new(flate2::Compression::new(6), false);
        let mut out = vec![0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 3];
        let pieces: Vec<&[u8]> = data.chunks(piece).collect();
        for (k, p) in pieces.iter().enumerate() {
            let f = if k + 1 == pieces.len() {
                FlushCompress::Finish
            } else {
                flush
            };
            let mut input = *p;
            loop {
                out.reserve(1 << 16);
                let before = c.total_in();
                let st = c.compress_vec(input, &mut out, f).unwrap();
                input = &input[(c.total_in() - before) as usize..];
                let room = out.len() < out.capacity();
                if input.is_empty()
                    && room
                    && (f != FlushCompress::Finish || st == Status::StreamEnd)
                {
                    break;
                }
            }
        }
        out.extend(libdeflater::crc32(data).to_le_bytes());
        out.extend((data.len() as u32).to_le_bytes());
        out
    }

    #[test]
    fn flushed_like_pigz() {
        let data = sequence(3_000_000, 21);
        for flush in [flate2::FlushCompress::Sync, flate2::FlushCompress::Partial] {
            let z = flushed(&data, 40_000, flush);
            assert!(z.len() > 4 * CHUNK);
            let (got, taken, in_order) = read_stats(z.clone(), 4).unwrap();
            assert!(got == data, "{flush:?}");
            let n = z.len().div_ceil(CHUNK);
            assert!(
                taken > n / 2 && in_order * 4 <= n,
                "{flush:?}: {taken} of {n} taken, {in_order} in order"
            );
        }
    }

    #[test]
    fn members_stored_blocks_and_binary() {
        let data = sequence(3_000_000, 9);
        // many members of different levels, stored ones among them
        let mut z = Vec::new();
        let mut at = 0;
        let mut k = 0;
        while at < data.len() {
            let n = [70_000, 3, 250_000, 10_000, 130_000][k % 5].min(data.len() - at);
            z.extend(gz(&data[at..at + n], [6, 0, 1, 9, 0][k % 5]));
            at += n;
            k += 1;
        }
        assert!(z.len() > 4 * CHUNK);
        for threads in [1, 4] {
            assert!(
                read(z.clone(), threads).unwrap() == data,
                "{threads} threads"
            );
        }
        // bytes that aren't text: random (stored blocks), and sparse
        let mut s = 1u64;
        let bin: Vec<u8> = (0..2_000_000u64)
            .map(|i| {
                s = s
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                let b = (s >> 56) as u8;
                if i < 1_000_000 {
                    b
                } else {
                    b * (b < 40) as u8
                }
            })
            .collect();
        let zb = gz(&bin, 6);
        assert!(zb.len() > 4 * CHUNK);
        assert!(read(zb, 6).unwrap() == bin);
    }

    #[test]
    fn corrupt_and_cut_files_are_errors() {
        let data = sequence(3_000_000, 13);
        let z = gz(&data, 6);
        for threads in [1, 4] {
            let cut = z[..z.len() * 2 / 3].to_vec();
            assert!(read(cut, threads).is_err());
            let mut bad = z.clone();
            let at = bad.len() - 6;
            bad[at] ^= 1; // the length in the trailer
            assert!(read(bad, threads).is_err());
            let mut bad = z.clone();
            let at = bad.len() / 2;
            bad[at] ^= 0x10;
            assert!(read(bad, threads).is_err());
        }
    }
}
