//! BGZF (blocked gzip, as written by `bgzip`/htslib) support.
//!
//! * [`ParReader`]: a `Read` that inflates BGZF blocks on a pool of worker
//!   threads with libdeflate and hands them back in order. BGZF blocks are
//!   independent deflate streams with their uncompressed size and CRC in the
//!   footer, so they can be decompressed in parallel without any guessing.
//! * [`RandomReader`]: seeks straight to the block holding an uncompressed
//!   offset, using a `.gzi` index (for `extract`/`faidx` on `.fa.gz`), or
//!   reads the chunk between two virtual offsets, as a tabix or CSI index
//!   gives them ([`virtual_offset`], [`split_virtual`]).
//! * [`ParWriter`]: compresses output into BGZF blocks in parallel, so
//!   `-o out.fa.gz` is both fast and indexable by `mmft faidx`/`samtools faidx`.
//!
//! ```
//! use mmft::io::bgzf::{self, ParReader, ParWriter, RandomReader};
//! use std::io::{Read, Write};
//! use std::sync::Arc;
//!
//! # let dir = std::env::temp_dir().join(format!("mmft-doc-bgzf-{}", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! let path = dir.join("lines.txt.gz");
//! let text: Vec<u8> = (0..200_000).flat_map(|i| format!("line {i}\n").into_bytes()).collect();
//!
//! // compress on 4 threads, at libdeflate level 6
//! let mut w = ParWriter::new(Box::new(std::fs::File::create(&path)?), 4, 6);
//! w.write_all(&text)?;
//! w.finish()?;
//!
//! // and inflate on 4 (any gzip reader can read it too)
//! let mut back = Vec::new();
//! ParReader::new(Box::new(std::fs::File::open(&path)?), 4).read_to_end(&mut back)?;
//! assert_eq!(back, text);
//!
//! // any range, through the block list (what a .gzi holds)
//! let mut r = RandomReader::open(&path, Arc::new(bgzf::scan_blocks(&path)?))?;
//! let mut part = Vec::new();
//! r.read_at(1_000_000, 12, &mut part)?;
//! assert_eq!(part, &text[1_000_000..1_000_012]);
//!
//! // or by virtual offset, with no block list: here from 10 bytes into the
//! // block at byte 0 to 20 bytes into it
//! let mut r = RandomReader::open_unindexed(&path)?;
//! let mut chunk = Vec::new();
//! r.read_virtual(bgzf::virtual_offset(0, 10), bgzf::virtual_offset(0, 20), &mut chunk)?;
//! assert_eq!(chunk, &text[10..20]);
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok::<(), std::io::Error>(())
//! ```

use libdeflater::{CompressionLvl, Compressor, Decompressor};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufReader, Read, Seek, SeekFrom, Write};
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{sync_channel, Receiver, SyncSender};
use std::sync::{Arc, Mutex};
use std::thread::{self, JoinHandle};

/// Blocks handed to one worker at a time (~2 MiB uncompressed).
const BLOCKS_PER_JOB: usize = 32;
/// Most inflate threads a [`ParReader`] uses: one reader takes the data at
/// about what 4 threads inflate (2.5 GB/s), so more only cost memory.
pub const MAX_READER_THREADS: usize = 8;
/// Max uncompressed payload per BGZF block (same as htslib).
const BLOCK_DATA: usize = 0xff00;
/// The 28-byte empty block htslib writes as an end-of-file marker.
pub const EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

fn bad(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// True if `head` (the first bytes of a stream) looks like a BGZF block header.
pub fn is_bgzf(head: &[u8]) -> bool {
    head.len() >= 16
        && head[0] == 0x1f
        && head[1] == 0x8b
        && head[2] == 8
        && head[3] & 4 != 0
        && head[12] == b'B'
        && head[13] == b'C'
}

#[derive(Clone, Copy)]
struct BlockInfo {
    /// start of the deflate payload inside the job's `data`
    start: usize,
    clen: usize,
    crc: u32,
    isize: u32,
}

/// What comes next in a BGZF stream.
enum Next {
    /// a BGZF block, its deflate payload appended to `data`; and its total
    /// compressed size
    Block(BlockInfo, u64),
    /// a gzip member that isn't a BGZF block (no `BC` field to say how long
    /// it is): the bytes of it read
    Member(Vec<u8>),
    /// bytes that aren't gzip: those read of them
    NotGzip(Vec<u8>),
    End,
}

fn truncated(at: u64) -> io::Error {
    io::Error::new(
        io::ErrorKind::UnexpectedEof,
        format!("BGZF input is truncated: the block at byte {at} is cut off"),
    )
}

/// Fills `buf` as far as `r` goes; returns how much was read.
fn read_full<R: Read>(r: &mut R, buf: &mut [u8]) -> io::Result<usize> {
    let mut got = 0;
    while got < buf.len() {
        match r.read(&mut buf[got..]) {
            Ok(0) => break,
            Ok(n) => got += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(got)
}

/// Reads what comes next in a BGZF stream, at compressed offset `at` (for
/// messages): a block (its payload appended to `data`), the start of some
/// other gzip member, non-gzip bytes, or the end.
fn read_block<R: Read>(r: &mut R, data: &mut Vec<u8>, at: u64) -> io::Result<Next> {
    let mut hdr = [0u8; 12];
    let got = read_full(r, &mut hdr)?;
    if got == 0 {
        return Ok(Next::End);
    }
    if hdr[0] != 0x1f || (got > 1 && hdr[1] != 0x8b) {
        return Ok(Next::NotGzip(hdr[..got].to_vec()));
    }
    if got < 12 {
        return Err(truncated(at));
    }
    if hdr[2] != 8 {
        return Err(bad(format!(
            "the gzip member at byte {at} isn't deflate data (corrupt file?)"
        )));
    }
    if hdr[3] & 4 == 0 {
        return Ok(Next::Member(hdr.to_vec()));
    }
    let xlen = u16::from_le_bytes([hdr[10], hdr[11]]) as usize;
    let mut extra = vec![0u8; xlen];
    if read_full(r, &mut extra)? < xlen {
        return Err(truncated(at));
    }
    let mut bsize = None;
    let mut i = 0;
    while i + 4 <= xlen {
        let slen = u16::from_le_bytes([extra[i + 2], extra[i + 3]]) as usize;
        if extra[i] == b'B' && extra[i + 1] == b'C' && slen == 2 && i + 6 <= xlen {
            bsize = Some(u16::from_le_bytes([extra[i + 4], extra[i + 5]]) as usize);
        }
        i += 4 + slen;
    }
    let Some(bsize) = bsize else {
        return Ok(Next::Member([&hdr[..], &extra[..]].concat()));
    };
    let total = bsize + 1;
    let rest = total
        .checked_sub(12 + xlen + 8)
        .ok_or_else(|| bad(format!("the BGZF block at byte {at} has a bad size")))?;
    let start = data.len();
    data.resize(start + rest + 8, 0);
    if read_full(r, &mut data[start..])? < rest + 8 {
        data.truncate(start);
        return Err(truncated(at));
    }
    let f = &data[start + rest..];
    let crc = u32::from_le_bytes([f[0], f[1], f[2], f[3]]);
    let isize = u32::from_le_bytes([f[4], f[5], f[6], f[7]]);
    if isize as usize > 65536 {
        return Err(bad(format!(
            "the BGZF block at byte {at} claims more than 64 KiB of data"
        )));
    }
    data.truncate(start + rest);
    Ok(Next::Block(
        BlockInfo {
            start,
            clen: rest,
            crc,
            isize,
        },
        total as u64,
    ))
}

/// A buffered BGZF stream that can take back the bytes of a member header
/// (for a gzip decoder to read again) and counts the bytes consumed.
struct Src {
    back: Vec<u8>,
    pos: usize,
    inner: BufReader<Box<dyn Read + Send>>,
    at: u64,
}

impl Src {
    fn new(inner: Box<dyn Read + Send>) -> Self {
        Src {
            back: Vec::new(),
            pos: 0,
            inner: BufReader::with_capacity(1 << 20, inner),
            at: 0,
        }
    }

    fn unread(&mut self, b: &[u8]) {
        let mut v = b.to_vec();
        v.extend_from_slice(&self.back[self.pos..]);
        (self.back, self.pos) = (v, 0);
        self.at -= b.len() as u64;
    }
}

impl io::BufRead for Src {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.pos < self.back.len() {
            return Ok(&self.back[self.pos..]);
        }
        self.inner.fill_buf()
    }

    fn consume(&mut self, n: usize) {
        self.at += n as u64;
        if self.pos < self.back.len() {
            self.pos += n;
        } else {
            self.inner.consume(n);
        }
    }
}

impl Read for Src {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        use io::BufRead;
        let b = self.fill_buf()?;
        let n = b.len().min(out.len());
        out[..n].copy_from_slice(&b[..n]);
        self.consume(n);
        Ok(n)
    }
}

/// Bytes of a non-BGZF gzip member inflated at a time.
const MEMBER_CHUNK: usize = 2 << 20;

/// What a reader warns about once it has read to the end.
#[derive(Default, Clone, Copy)]
struct EndNote {
    /// the last block wasn't the empty one htslib ends files with
    no_eof_marker: bool,
    /// bytes after the last member that aren't gzip (and not all zero)
    trailing: Option<u64>,
}

impl EndNote {
    fn warn(&self) {
        if let Some(n) = self.trailing {
            super::inflate::warn_trailing(n);
        }
        if self.no_eof_marker {
            // like htslib: data may be cut off at a block boundary
            eprintln!("mmft: warning: BGZF input has no end-of-file marker; it may be truncated");
        }
    }
}

/// Work from a BGZF stream, in order.
enum Unit {
    /// whole BGZF blocks, their payloads in `data`, to inflate on any thread
    Blocks(Vec<u8>, Vec<BlockInfo>),
    /// the inflated data of a gzip member that isn't a BGZF block (as
    /// `cat a.fa.gz b.fa.gz` gives when only `a` is BGZF): such a member
    /// can't be split, so it is inflated here, in turn
    Inflated(Vec<u8>),
}

/// Cuts a BGZF stream into [`Unit`]s, about 2 MiB of data each.
struct Producer {
    src: Option<Src>,
    /// the gzip member being inflated, and where it started
    member: Option<(flate2::bufread::GzDecoder<Src>, u64)>,
    last_empty: bool,
    /// an error after some blocks, given once those are out
    pending: Option<io::Error>,
    note: EndNote,
}

impl Producer {
    fn new(inner: Box<dyn Read + Send>) -> Self {
        Producer {
            src: Some(Src::new(inner)),
            member: None,
            last_empty: false,
            pending: None,
            note: EndNote::default(),
        }
    }

    fn next(&mut self) -> io::Result<Option<Unit>> {
        if let Some(e) = self.pending.take() {
            return Err(e);
        }
        loop {
            if let Some((dec, at)) = &mut self.member {
                let mut buf = vec![0u8; MEMBER_CHUNK];
                let n = read_full(dec, &mut buf).map_err(|e| {
                    io::Error::new(e.kind(), format!("gzip member at byte {at}: {e}"))
                })?;
                if n > 0 {
                    buf.truncate(n);
                    return Ok(Some(Unit::Inflated(buf)));
                }
                // the member is done, its CRC and length checked: on to
                // what follows it
                let (dec, _) = self.member.take().expect("just used");
                self.src = Some(dec.into_inner());
                self.last_empty = true;
            }
            let Some(src) = self.src.as_mut() else {
                return Ok(None);
            };
            let mut data = Vec::with_capacity(BLOCKS_PER_JOB * 24 * 1024);
            let mut blocks = Vec::with_capacity(BLOCKS_PER_JOB);
            while blocks.len() < BLOCKS_PER_JOB {
                let at = src.at;
                match read_block(src, &mut data, at) {
                    Ok(Next::Block(b, _)) => {
                        self.last_empty = b.isize == 0;
                        if b.isize > 0 {
                            blocks.push(b);
                        }
                    }
                    Ok(Next::Member(head)) => {
                        src.unread(&head);
                        let src = self.src.take().expect("just used");
                        self.member = Some((flate2::bufread::GzDecoder::new(src), at));
                        break;
                    }
                    Ok(Next::NotGzip(head)) => {
                        // ignored with a warning, as gzip does (zero padding
                        // silently)
                        let mut n = head.len() as u64;
                        let mut zero = head.iter().all(|&b| b == 0);
                        let mut buf = vec![0u8; 1 << 16];
                        loop {
                            let k = read_full(src, &mut buf)?;
                            if k == 0 {
                                break;
                            }
                            zero &= buf[..k].iter().all(|&b| b == 0);
                            n += k as u64;
                        }
                        if !zero {
                            self.note.trailing = Some(n);
                        }
                        self.end();
                        break;
                    }
                    Ok(Next::End) => {
                        self.end();
                        break;
                    }
                    Err(e) if blocks.is_empty() => return Err(e),
                    Err(e) => {
                        self.pending = Some(e);
                        break;
                    }
                }
            }
            if !blocks.is_empty() {
                return Ok(Some(Unit::Blocks(data, blocks)));
            }
            if self.member.is_none() && self.pending.is_none() {
                return Ok(None);
            }
            if let Some(e) = self.pending.take() {
                return Err(e);
            }
        }
    }

    fn end(&mut self) {
        self.note.no_eof_marker = !self.last_empty;
        self.src = None;
    }
}

fn inflate_block(d: &mut Decompressor, src: &[u8], dst: &mut [u8], crc: u32) -> io::Result<()> {
    match d.deflate_decompress(src, dst) {
        Ok(n) if n == dst.len() => {}
        _ => return Err(bad("BGZF block failed to decompress (corrupt file?)")),
    }
    if libdeflater::crc32(dst) != crc {
        return Err(bad("BGZF block CRC mismatch (corrupt file?)"));
    }
    Ok(())
}

struct Job {
    seq: u64,
    data: Vec<u8>,
    blocks: Vec<BlockInfo>,
}

/// A [`par_map`] job: blocks to inflate, or data already inflated.
enum MapJob {
    Blocks(Job),
    Inflated(Vec<u8>),
}

type Chunk = io::Result<(Vec<u8>, usize)>;

/// Parallel, order-preserving BGZF decompressor: a [`Read`] of the
/// uncompressed stream. Other gzip members in it (a plain `.gz` appended to
/// a BGZF file, say) are inflated in turn, as gzip would; a plain gzip
/// stream is better read with [`super::input::open`], which picks. Bytes
/// after the last member that aren't gzip are ignored with a warning, as
/// gzip does, and so is a missing end-of-file block, once read to the end.
pub struct ParReader {
    rx: Receiver<(u64, Chunk)>,
    pending: BTreeMap<u64, Chunk>,
    next: u64,
    cur: Vec<u8>,
    cur_len: usize,
    cur_pos: usize,
    pool: Arc<Mutex<Vec<Vec<u8>>>>,
    /// gives a job's credit back once its data has been read
    credit: SyncSender<()>,
    done: bool,
    /// set by the producer at the end of the input
    note: Arc<Mutex<EndNote>>,
}

impl ParReader {
    /// Inflates the BGZF stream `inner` on `threads` worker threads (at
    /// most [`MAX_READER_THREADS`]), about 2 MiB of blocks per job. At most
    /// two jobs per thread are in flight, whether queued, inflating or
    /// waiting to be read, so memory stays under about 6 MiB per thread
    /// (50 MiB at 8) however far ahead the workers could get.
    pub fn new(inner: Box<dyn Read + Send>, threads: usize) -> Self {
        let threads = crate::util::threads_or_default(threads).min(MAX_READER_THREADS);
        // a job needs a credit to be issued, and its credit comes back when
        // the reader has used it: whatever order jobs finish in, no more
        // than `window` exist at once
        let window = 2 * threads;
        let (credit, credits) = sync_channel::<()>(window);
        for _ in 0..window {
            credit.send(()).expect("the receiver is alive");
        }
        let (job_tx, job_rx) = sync_channel::<Job>(window);
        // one more slot, for the producer's error after a full window
        let (res_tx, res_rx) = sync_channel::<(u64, Chunk)>(window + 1);
        let job_rx = Arc::new(Mutex::new(job_rx));
        let pool: Arc<Mutex<Vec<Vec<u8>>>> = Arc::new(Mutex::new(Vec::new()));

        for _ in 0..threads {
            let job_rx = Arc::clone(&job_rx);
            let res_tx = res_tx.clone();
            let pool = Arc::clone(&pool);
            thread::spawn(move || {
                let mut d = Decompressor::new();
                loop {
                    let job = { job_rx.lock().unwrap().recv() };
                    let Ok(job) = job else { break };
                    let total: usize = job.blocks.iter().map(|b| b.isize as usize).sum();
                    let mut out = pool.lock().unwrap().pop().unwrap_or_default();
                    if out.len() < total {
                        out.resize(total, 0);
                    }
                    let mut o = 0;
                    let mut res = Ok(());
                    for b in &job.blocks {
                        let n = b.isize as usize;
                        let src = &job.data[b.start..b.start + b.clen];
                        if let Err(e) = inflate_block(&mut d, src, &mut out[o..o + n], b.crc) {
                            res = Err(e);
                            break;
                        }
                        o += n;
                    }
                    let msg = res.map(|_| (out, total));
                    if res_tx.send((job.seq, msg)).is_err() {
                        break;
                    }
                }
            });
        }

        // producer: splits the compressed stream into jobs of whole blocks,
        // and inflates any other gzip members itself
        let note = Arc::new(Mutex::new(EndNote::default()));
        let note_w = Arc::clone(&note);
        thread::spawn(move || {
            let mut p = Producer::new(inner);
            let mut seq = 0u64;
            loop {
                match p.next() {
                    Ok(Some(unit)) => {
                        // waits until the reader has used a job (or is gone)
                        if credits.recv().is_err() {
                            return;
                        }
                        let sent = match unit {
                            Unit::Blocks(data, blocks) => {
                                job_tx.send(Job { seq, data, blocks }).is_ok()
                            }
                            Unit::Inflated(buf) => {
                                let n = buf.len();
                                res_tx.send((seq, Ok((buf, n)))).is_ok()
                            }
                        };
                        if !sent {
                            return;
                        }
                        seq += 1;
                    }
                    Ok(None) => {
                        *note_w.lock().unwrap() = p.note;
                        return;
                    }
                    Err(e) => {
                        let _ = res_tx.send((seq, Err(e)));
                        return;
                    }
                }
            }
        });

        ParReader {
            rx: res_rx,
            pending: BTreeMap::new(),
            next: 0,
            cur: Vec::new(),
            cur_len: 0,
            cur_pos: 0,
            pool,
            credit,
            done: false,
            note,
        }
    }
}

impl Read for ParReader {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        while self.cur_pos == self.cur_len {
            if self.done {
                return Ok(0);
            }
            if self.cur.capacity() > 0 {
                let buf = std::mem::take(&mut self.cur);
                self.pool.lock().unwrap().push(buf);
                // that job is used up: the producer may issue another
                let _ = self.credit.send(());
            }
            let item = loop {
                if let Some(x) = self.pending.remove(&self.next) {
                    break Some(x);
                }
                match self.rx.recv() {
                    Ok((seq, r)) => {
                        self.pending.insert(seq, r);
                    }
                    Err(_) => break None,
                }
            };
            match item {
                None => {
                    // warned here, not when the producer got there: a reader
                    // dropped early (one that only looked at the first
                    // record, say) warns about nothing
                    self.done = true;
                    self.note.lock().unwrap().warn();
                    return Ok(0);
                }
                Some(Err(e)) => {
                    self.done = true;
                    return Err(e);
                }
                Some(Ok((buf, len))) => {
                    self.next += 1;
                    self.cur = buf;
                    self.cur_len = len;
                    self.cur_pos = 0;
                }
            }
        }
        let n = out.len().min(self.cur_len - self.cur_pos);
        out[..n].copy_from_slice(&self.cur[self.cur_pos..self.cur_pos + n]);
        self.cur_pos += n;
        Ok(n)
    }
}

/// Inflates a BGZF stream on `threads` workers and runs `work` on each
/// decompressed job (~2 MiB, whole blocks) right after inflating it, while
/// it is still in cache; `consume` then gets each job's data and result in
/// stream order. This is how scans of `.fa.gz` use every core, not just
/// for decompression.
#[doc(hidden)]
pub fn par_map<S, O, N, W, C>(
    inner: Box<dyn Read + Send>,
    threads: usize,
    init: N,
    work: W,
    mut consume: C,
) -> anyhow::Result<()>
where
    O: Send,
    N: Fn() -> S + Sync,
    W: Fn(&mut S, &[u8]) -> O + Sync,
    C: FnMut(&[u8], O) -> anyhow::Result<()>,
{
    let threads = crate::util::threads_or_default(threads);
    let mut p = Producer::new(inner);
    let note = Mutex::new(None);
    let note_ref = &note;
    let pool: Mutex<Vec<Vec<u8>>> = Mutex::new(Vec::new());
    let produce = move || -> anyhow::Result<Option<MapJob>> {
        Ok(match p.next()? {
            Some(Unit::Blocks(data, blocks)) => Some(MapJob::Blocks(Job {
                seq: 0,
                data,
                blocks,
            })),
            Some(Unit::Inflated(buf)) => Some(MapJob::Inflated(buf)),
            None => {
                *note_ref.lock().unwrap() = Some(p.note);
                None
            }
        })
    };
    let pool_ref = &pool;
    crate::par::ordered(
        threads,
        produce,
        || (Decompressor::new(), init()),
        |(d, st), job: MapJob| -> io::Result<(Vec<u8>, usize, O)> {
            let job = match job {
                MapJob::Blocks(job) => job,
                MapJob::Inflated(buf) => {
                    let res = work(st, &buf);
                    let n = buf.len();
                    return Ok((buf, n, res));
                }
            };
            let total: usize = job.blocks.iter().map(|b| b.isize as usize).sum();
            let mut out = pool_ref.lock().unwrap().pop().unwrap_or_default();
            if out.len() < total {
                out.resize(total, 0);
            }
            let mut o = 0;
            for b in &job.blocks {
                let n = b.isize as usize;
                inflate_block(
                    d,
                    &job.data[b.start..b.start + b.clen],
                    &mut out[o..o + n],
                    b.crc,
                )?;
                o += n;
            }
            let res = work(st, &out[..total]);
            Ok((out, total, res))
        },
        |res| {
            let (out, total, o) = res?;
            consume(&out[..total], o)?;
            pool_ref.lock().unwrap().push(out);
            Ok(())
        },
    )?;
    // all of it read: now say what was odd about its end
    if let Some(n) = note.into_inner().unwrap() {
        n.warn();
    }
    Ok(())
}

/// Lists every block of a BGZF file as (compressed offset, uncompressed
/// offset), as [`read_gzi`] gives them and [`RandomReader`] takes them.
/// Only headers are parsed; nothing is inflated, so this is fast even
/// without a `.gzi`.
pub fn scan_blocks(path: impl AsRef<Path>) -> io::Result<Vec<(u64, u64)>> {
    let path = path.as_ref();
    let mut r = BufReader::with_capacity(1 << 20, File::open(path)?);
    let mut out = Vec::new();
    let (mut coff, mut uoff) = (0u64, 0u64);
    let mut scratch = Vec::with_capacity(65536);
    loop {
        scratch.clear();
        match read_block(&mut r, &mut scratch, coff)? {
            // bytes after the data: ignored (readers warn about them)
            Next::End | Next::NotGzip(_) => break,
            Next::Member(_) => {
                return Err(bad(format!(
                    "{}: the gzip member at byte {coff} isn't a BGZF block, so the file can't be indexed; recompress it with bgzip or `mmft seq -o out.fa.gz {0}`",
                    path.display()
                )))
            }
            Next::Block(b, csize) => {
                // like htslib, empty blocks (the EOF marker) get no entry
                if b.isize > 0 {
                    out.push((coff, uoff));
                }
                coff += csize;
                uoff += b.isize as u64;
            }
        }
    }
    Ok(out)
}

/// Writes a `.gzi` index in htslib's format (as `bgzip -r` does): a
/// little-endian u64 count, then (compressed, uncompressed) u64 offset
/// pairs for every block but the first. `blocks` is as [`scan_blocks`]
/// gives it.
pub fn write_gzi<W: Write>(w: &mut W, blocks: &[(u64, u64)]) -> io::Result<()> {
    let entries: Vec<&(u64, u64)> = blocks.iter().filter(|b| **b != (0, 0)).collect();
    w.write_all(&(entries.len() as u64).to_le_bytes())?;
    for (c, u) in entries {
        w.write_all(&c.to_le_bytes())?;
        w.write_all(&u.to_le_bytes())?;
    }
    Ok(())
}

/// Reads a `.gzi` (from `bgzip -r`, `samtools faidx` or [`write_gzi`]) as
/// the block list [`RandomReader`] takes, first block included.
pub fn read_gzi(path: impl AsRef<Path>) -> io::Result<Vec<(u64, u64)>> {
    let path = path.as_ref();
    let mut raw = Vec::new();
    File::open(path)?.read_to_end(&mut raw)?;
    if raw.len() < 8 {
        return Err(bad(format!("{}: truncated .gzi", path.display())));
    }
    let n = u64::from_le_bytes(raw[..8].try_into().unwrap()) as usize;
    if raw.len() != 8 + n * 16 {
        return Err(bad(format!("{}: malformed .gzi", path.display())));
    }
    let mut out = Vec::with_capacity(n + 1);
    out.push((0, 0));
    for i in 0..n {
        let o = 8 + i * 16;
        let c = u64::from_le_bytes(raw[o..o + 8].try_into().unwrap());
        let u = u64::from_le_bytes(raw[o + 8..o + 16].try_into().unwrap());
        out.push((c, u));
    }
    Ok(out)
}

/// A BGZF virtual offset, as tabix, CSI and BAI indexes give them: the
/// compressed offset of a block (`coff`, under 2^48) shifted 16 bits left,
/// OR the offset into that block's uncompressed data.
///
/// ```
/// use mmft::io::bgzf::{split_virtual, virtual_offset};
/// let v = virtual_offset(1_234_567, 89);
/// assert_eq!(v, 1_234_567 << 16 | 89);
/// assert_eq!(split_virtual(v), (1_234_567, 89));
/// ```
#[inline]
pub fn virtual_offset(coff: u64, within: u16) -> u64 {
    debug_assert!(coff < 1 << 48, "BGZF compressed offset {coff} is over 2^48");
    coff << 16 | within as u64
}

/// The parts of virtual offset `v`: the compressed offset of its block, and
/// the offset into the block's uncompressed data ([`virtual_offset`]).
#[inline]
pub fn split_virtual(v: u64) -> (u64, u16) {
    (v >> 16, v as u16)
}

/// Random access into a BGZF file: by uncompressed offset through its block
/// list (a `.gzi`, or [`scan_blocks`]), or by virtual offset, as tabix and
/// CSI indexes give them, with no block list at all. Keeps the most
/// recently inflated block, so sorted or nearby reads stay cheap.
pub struct RandomReader {
    file: BufReader<File>,
    gzi: Arc<Vec<(u64, u64)>>,
    /// opened without a block list: reads by virtual offset only
    unindexed: bool,
    d: Decompressor,
    cdata: Vec<u8>,
    cache: Option<Cached>,
}

/// The block [`RandomReader`] inflated last.
struct Cached {
    /// compressed offset
    coff: u64,
    /// uncompressed offset, when known (reads by virtual offset don't need it)
    uoff: Option<u64>,
    /// compressed size
    csize: u64,
    data: Vec<u8>,
}

impl RandomReader {
    /// Opens the BGZF file `path` with its block list (from [`read_gzi`] or
    /// [`scan_blocks`]; shared, so several readers can use one), to read by
    /// uncompressed offset ([`RandomReader::read_at`]), and by virtual
    /// offset too.
    pub fn open(path: impl AsRef<Path>, gzi: Arc<Vec<(u64, u64)>>) -> io::Result<Self> {
        let path = path.as_ref();
        Ok(RandomReader {
            file: BufReader::with_capacity(1 << 16, File::open(path)?),
            gzi,
            unindexed: false,
            d: Decompressor::new(),
            cdata: Vec::with_capacity(65536),
            cache: None,
        })
    }

    /// Opens the BGZF file `path` without a block list, to read it by
    /// virtual offset ([`RandomReader::read_virtual`]): the chunks a tabix
    /// or CSI index gives need nothing else. Nothing is read until then.
    pub fn open_unindexed(path: impl AsRef<Path>) -> io::Result<Self> {
        let mut r = Self::open(path.as_ref(), Arc::new(Vec::new()))?;
        r.unindexed = true;
        Ok(r)
    }

    /// Loads the block at compressed offset `coff` (uncompressed offset
    /// `uoff`, if known); `hint` ends the messages for a missing block.
    fn load(&mut self, coff: u64, uoff: Option<u64>, hint: &str) -> io::Result<()> {
        if let Some(c) = self.cache.as_mut().filter(|c| c.coff == coff) {
            c.uoff = c.uoff.or(uoff);
            return Ok(());
        }
        self.file.seek(SeekFrom::Start(coff))?;
        self.cdata.clear();
        let (b, csize) = match read_block(&mut self.file, &mut self.cdata, coff)? {
            Next::Block(b, csize) => (b, csize),
            Next::End => return Err(bad(format!("read past the end of the BGZF data ({hint})"))),
            Next::Member(_) | Next::NotGzip(_) => {
                return Err(bad(format!("no BGZF block at byte {coff} ({hint})")))
            }
        };
        let mut data = match self.cache.take() {
            Some(c) => c.data,
            None => Vec::new(),
        };
        data.resize(b.isize as usize, 0);
        inflate_block(&mut self.d, &self.cdata[..b.clen], &mut data, b.crc)?;
        self.cache = Some(Cached {
            coff,
            uoff,
            csize,
            data,
        });
        Ok(())
    }

    /// Appends `len` uncompressed bytes starting at uncompressed offset
    /// `off`. Needs the block list: a reader from
    /// [`RandomReader::open_unindexed`] reads by virtual offset only.
    pub fn read_at(&mut self, off: u64, len: usize, out: &mut Vec<u8>) -> io::Result<()> {
        if self.unindexed {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "this RandomReader has no block list, so it reads by virtual offset only (read_virtual); open it with RandomReader::open and a .gzi or scan_blocks to read by uncompressed offset",
            ));
        }
        let i = self.gzi.partition_point(|e| e.1 <= off).saturating_sub(1);
        // an empty list (a BGZF file with no data) starts at the start
        let (mut coff, mut uoff) = self.gzi.get(i).copied().unwrap_or((0, 0));
        // the cached block may be a better (later) starting point
        if let Some(Cached {
            coff: c,
            uoff: Some(u),
            data,
            ..
        }) = &self.cache
        {
            if *u <= off && off < *u + data.len() as u64 {
                coff = *c;
                uoff = *u;
            }
        }
        let mut need = len;
        let mut pos = off;
        while need > 0 {
            self.load(coff, Some(uoff), "stale .fai/.gzi?")?;
            let c = self.cache.as_ref().unwrap();
            let blen = c.data.len() as u64;
            if pos < uoff + blen {
                let s = (pos - uoff) as usize;
                let n = need.min(c.data.len() - s);
                out.extend_from_slice(&c.data[s..s + n]);
                need -= n;
                pos += n as u64;
            }
            // empty blocks (EOF markers, also found mid-file in concatenated
            // BGZF) are skipped; reading past the real end fails in `load`
            coff += c.csize;
            uoff += blen;
        }
        Ok(())
    }

    /// Appends the uncompressed bytes from virtual offset `beg` up to
    /// virtual offset `end`: one chunk of a tabix or CSI index, which holds
    /// whole records. `end` may be at the end of a block's data or at the
    /// start of the next block, as htslib writes either; empty blocks (the
    /// end-of-file marker, and those inside concatenated BGZF files) are
    /// passed over. `end == beg` reads nothing; `end` before `beg`, or an
    /// offset past the end of its block's data, is an error.
    ///
    /// ```
    /// use mmft::io::bgzf::{self, ParWriter, RandomReader};
    /// use std::io::Write;
    ///
    /// # let dir = std::env::temp_dir().join(format!("mmft-doc-rv-{}", std::process::id()));
    /// # std::fs::create_dir_all(&dir)?;
    /// let path = dir.join("lines.txt.gz");
    /// let text: Vec<u8> = (0..100_000).flat_map(|i| format!("line {i}\n").into_bytes()).collect();
    /// let mut w = ParWriter::new(Box::new(std::fs::File::create(&path)?), 2, 6);
    /// w.write_all(&text)?;
    /// w.finish()?;
    ///
    /// // say an index gives the chunk from 100 bytes into the second block to
    /// // the start of the fourth (the block list here is only to make them)
    /// let blocks = bgzf::scan_blocks(&path)?; // (compressed, uncompressed) offsets
    /// let beg = bgzf::virtual_offset(blocks[1].0, 100);
    /// let end = bgzf::virtual_offset(blocks[3].0, 0);
    ///
    /// let mut r = RandomReader::open_unindexed(&path)?;
    /// let mut chunk = Vec::new();
    /// r.read_virtual(beg, end, &mut chunk)?;
    /// assert_eq!(chunk, &text[blocks[1].1 as usize + 100..blocks[3].1 as usize]);
    /// # std::fs::remove_dir_all(&dir)?;
    /// # Ok::<(), std::io::Error>(())
    /// ```
    pub fn read_virtual(&mut self, beg: u64, end: u64, out: &mut Vec<u8>) -> io::Result<()> {
        let show = |v: u64| {
            let (c, w) = split_virtual(v);
            format!("virtual offset {v} (block at byte {c}, offset {w})")
        };
        if end < beg {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "BGZF chunk ends at {} before it starts at {}",
                    show(end),
                    show(beg)
                ),
            ));
        }
        let (mut c, mut w) = split_virtual(beg);
        let (ec, ew) = split_virtual(end);
        let had = out.len();
        let res = (|| -> io::Result<()> {
            while (c, w) != (ec, ew) {
                if c > ec {
                    return Err(bad(format!(
                        "{} isn't at a BGZF block of this file (stale index?)",
                        show(end)
                    )));
                }
                self.load(c, None, "stale index?")?;
                let blk = self.cache.as_ref().unwrap();
                let stop = if c == ec { ew as usize } else { blk.data.len() };
                let bad_at = if w as usize > blk.data.len() {
                    Some(virtual_offset(c, w))
                } else if c == ec && ew as usize > blk.data.len() {
                    Some(end)
                } else {
                    None
                };
                if let Some(v) = bad_at {
                    return Err(bad(format!(
                        "{} is past the end of its block, which holds {} bytes (stale index?)",
                        show(v),
                        blk.data.len()
                    )));
                }
                out.extend_from_slice(&blk.data[w as usize..stop]);
                if c == ec {
                    break;
                }
                c += blk.csize;
                w = 0;
            }
            Ok(())
        })();
        if res.is_err() {
            out.truncate(had);
        }
        res
    }
}

/// Parallel BGZF compressor: a [`Write`]. Bytes written are cut into
/// 0xff00-byte blocks, compressed by worker threads and written in order by
/// a writer thread.
///
/// Call [`ParWriter::finish`] at the end: it writes the last block and the
/// EOF marker, and reports write errors. Dropping a `ParWriter` without it
/// still writes everything (ignoring errors) but leaves out the EOF marker,
/// so htslib reports the file as possibly truncated: an unfinished file
/// doesn't pass for a complete one.
pub struct ParWriter {
    buf: Vec<u8>,
    seq: u64,
    tx: Option<SyncSender<(u64, Vec<u8>)>>,
    writer: Option<JoinHandle<io::Result<()>>>,
    workers: Vec<JoinHandle<()>>,
    /// `finish` was called: the writer thread ends the file with the EOF block
    complete: Arc<AtomicBool>,
}

impl ParWriter {
    /// Compresses into `inner` on `threads` threads (0 for
    /// [`crate::default_threads`]) at libdeflate `level` (0-12; anything
    /// else means 6, the default).
    pub fn new(inner: Box<dyn Write + Send>, threads: usize, level: i32) -> Self {
        let threads = crate::util::threads_or_default(threads);
        let lvl = CompressionLvl::new(level).unwrap_or_default();
        let (tx, rx) = sync_channel::<(u64, Vec<u8>)>(threads * 2);
        let rx = Arc::new(Mutex::new(rx));
        let (out_tx, out_rx) = sync_channel::<(u64, io::Result<Vec<u8>>)>(threads * 4);
        let mut workers = Vec::new();
        for _ in 0..threads {
            let rx = Arc::clone(&rx);
            let out_tx = out_tx.clone();
            workers.push(thread::spawn(move || {
                let mut c = Compressor::new(lvl);
                loop {
                    let job = { rx.lock().unwrap().recv() };
                    let Ok((seq, raw)) = job else { break };
                    let mut out = Vec::with_capacity(raw.len() / 3 + 1024);
                    let mut res = Ok(());
                    for chunk in raw.chunks(BLOCK_DATA) {
                        if let Err(e) = compress_block(&mut c, chunk, &mut out) {
                            res = Err(e);
                            break;
                        }
                    }
                    if out_tx.send((seq, res.map(|_| out))).is_err() {
                        break;
                    }
                }
            }));
        }
        drop(out_tx);
        let complete = Arc::new(AtomicBool::new(false));
        let done = Arc::clone(&complete);
        let writer = thread::spawn(move || -> io::Result<()> {
            let mut inner = inner;
            let mut pending = BTreeMap::new();
            let mut next = 0u64;
            while let Ok((seq, r)) = out_rx.recv() {
                pending.insert(seq, r);
                while let Some(r) = pending.remove(&next) {
                    inner.write_all(&r?)?;
                    next += 1;
                }
            }
            if done.load(Ordering::Acquire) {
                inner.write_all(&EOF_BLOCK)?;
            }
            inner.flush()
        });
        ParWriter {
            buf: Vec::with_capacity(BLOCK_DATA * BLOCKS_PER_JOB),
            seq: 0,
            tx: Some(tx),
            writer: Some(writer),
            workers,
            complete,
        }
    }

    fn send(&mut self) -> io::Result<()> {
        if self.buf.is_empty() {
            return Ok(());
        }
        let raw = std::mem::replace(
            &mut self.buf,
            Vec::with_capacity(BLOCK_DATA * BLOCKS_PER_JOB),
        );
        let tx = self.tx.as_ref().unwrap();
        if tx.send((self.seq, raw)).is_err() {
            return self.finish_err();
        }
        self.seq += 1;
        Ok(())
    }

    fn finish_err(&mut self) -> io::Result<()> {
        self.tx = None;
        match self.writer.take().map(|w| w.join()) {
            Some(Ok(Err(e))) => Err(e),
            _ => Err(io::Error::other("BGZF writer thread failed")),
        }
    }

    /// Flushes everything, writes the EOF marker and waits for the writer.
    pub fn finish(&mut self) -> io::Result<()> {
        self.complete.store(true, Ordering::Release);
        self.close()
    }

    /// Sends the last job, closes the pipeline and waits until everything
    /// is written.
    fn close(&mut self) -> io::Result<()> {
        self.send()?;
        self.tx = None;
        for w in self.workers.drain(..) {
            let _ = w.join();
        }
        match self.writer.take() {
            Some(w) => w
                .join()
                .unwrap_or_else(|_| Err(io::Error::other("BGZF writer thread panicked"))),
            None => Ok(()),
        }
    }
}

pub(crate) fn compress_block(c: &mut Compressor, raw: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
    let bound = c.deflate_compress_bound(raw.len());
    let start = out.len();
    out.resize(start + 18 + bound + 8, 0);
    let n = c
        .deflate_compress(raw, &mut out[start + 18..start + 18 + bound])
        .map_err(|_| io::Error::other("deflate failed"))?;
    let total = 18 + n + 8;
    if total > 65536 {
        return Err(io::Error::other("BGZF block overflow"));
    }
    let hdr: [u8; 18] = [
        0x1f,
        0x8b,
        8,
        4,
        0,
        0,
        0,
        0,
        0,
        0xff,
        6,
        0,
        b'B',
        b'C',
        2,
        0,
        ((total - 1) & 0xff) as u8,
        ((total - 1) >> 8) as u8,
    ];
    out[start..start + 18].copy_from_slice(&hdr);
    let f = start + 18 + n;
    out[f..f + 4].copy_from_slice(&libdeflater::crc32(raw).to_le_bytes());
    out[f + 4..f + 8].copy_from_slice(&(raw.len() as u32).to_le_bytes());
    out.truncate(f + 8);
    Ok(())
}

impl Drop for ParWriter {
    fn drop(&mut self) {
        // not finished (and not failed): write the rest, without the EOF block
        if self.writer.is_some() {
            let _ = self.close();
        }
    }
}

impl Write for ParWriter {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        let cap = BLOCK_DATA * BLOCKS_PER_JOB;
        let room = cap - self.buf.len();
        let n = data.len().min(room);
        self.buf.extend_from_slice(&data[..n]);
        if self.buf.len() == cap {
            self.send()?;
        }
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bgzf_of(data: &[u8]) -> Vec<u8> {
        // tests run in parallel: a file of their own each
        static N: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let path = std::env::temp_dir().join(format!(
            "mmft-bgzf-test-{}-{}",
            std::process::id(),
            N.fetch_add(1, Ordering::Relaxed)
        ));
        let mut w = ParWriter::new(Box::new(File::create(&path).unwrap()), 2, 1);
        w.write_all(data).unwrap();
        w.finish().unwrap();
        drop(w);
        let z = std::fs::read(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        z
    }

    /// ~40 MB that compresses poorly: about 20 jobs, more than any window
    fn noise() -> Vec<u8> {
        (0..10_000_000u32)
            .flat_map(|i| (i.wrapping_mul(2_654_435_761) >> 7).to_le_bytes())
            .collect()
    }

    #[test]
    fn par_reader_keeps_order_whatever_the_threads() {
        let data = noise();
        let z = bgzf_of(&data);
        // small reads, so the producer waits on the reader's credits
        for threads in [1, 3, 8, 64] {
            let mut r = ParReader::new(Box::new(io::Cursor::new(z.clone())), threads);
            let (mut back, mut buf) = (Vec::with_capacity(data.len()), [0u8; 3000]);
            loop {
                let n = r.read(&mut buf).unwrap();
                if n == 0 {
                    break;
                }
                back.extend_from_slice(&buf[..n]);
            }
            assert!(back == data, "threads {threads}");
        }
    }

    #[test]
    fn par_reader_reports_a_late_error_and_stops_when_dropped() {
        let data = noise();
        let z = bgzf_of(&data);
        // cut inside a block, many windows in: an error, not a hang
        let cut = z[..z.len() * 3 / 4].to_vec();
        for threads in [1, 4] {
            let mut back = Vec::new();
            let r = ParReader::new(Box::new(io::Cursor::new(cut.clone())), threads)
                .read_to_end(&mut back);
            assert!(r.is_err(), "threads {threads}");
            assert!(data.starts_with(&back));
        }
        // dropped partway: the producer and workers see it and finish
        let mut r = ParReader::new(Box::new(io::Cursor::new(z)), 2);
        let mut buf = [0u8; 1 << 16];
        r.read_exact(&mut buf).unwrap();
        assert_eq!(&buf[..], &data[..1 << 16]);
        drop(r);
    }

    fn gzip_of(data: &[u8], extra: Option<&[u8]>) -> Vec<u8> {
        let mut b = flate2::GzBuilder::new();
        if let Some(x) = extra {
            b = b.extra(x.to_vec());
        }
        let mut e = b.write(Vec::new(), flate2::Compression::new(6));
        e.write_all(data).unwrap();
        e.finish().unwrap()
    }

    /// Reads `z` with a ParReader and with par_map, at several thread counts.
    fn both_ways(z: &[u8]) -> Vec<io::Result<Vec<u8>>> {
        let mut out = Vec::new();
        for threads in [1, 3, 8] {
            let mut back = Vec::new();
            let r = ParReader::new(Box::new(io::Cursor::new(z.to_vec())), threads)
                .read_to_end(&mut back);
            out.push(r.map(|_| back));
            let mut back = Vec::new();
            let r = par_map(
                Box::new(io::Cursor::new(z.to_vec())),
                threads,
                || (),
                |_, d| d.len(),
                |d, n| {
                    assert_eq!(d.len(), n);
                    back.extend_from_slice(d);
                    Ok(())
                },
            );
            out.push(r.map(|_| back).map_err(|e| io::Error::other(e.to_string())));
        }
        out
    }

    #[test]
    fn other_gzip_members_are_read_in_turn() {
        // BGZF, then members without a BC field (no extra field; another
        // extra subfield; empty; a big one, of several chunks), then BGZF
        let a = noise();
        let (b, c, d) = (b"plain member\n".to_vec(), b"XC member\n".to_vec(), noise());
        let z = [
            bgzf_of(&a[..3_000_000]),
            gzip_of(&b, None),
            gzip_of(&c, Some(b"XC\x02\x00ab")),
            gzip_of(b"", None),
            gzip_of(&d[..5_000_000], None),
            bgzf_of(&a[3_000_000..4_000_000]),
        ]
        .concat();
        let want = [
            &a[..3_000_000],
            &b,
            &c,
            &d[..5_000_000],
            &a[3_000_000..4_000_000],
        ]
        .concat();
        for r in both_ways(&z) {
            assert!(r.unwrap() == want);
        }
        // it reads, but has no block list
        let path = std::env::temp_dir().join(format!("mmft-bgzf-mixed-{}", std::process::id()));
        std::fs::write(&path, &z).unwrap();
        let e = scan_blocks(&path).unwrap_err().to_string();
        let _ = std::fs::remove_file(&path);
        assert!(e.contains("isn't a BGZF block"), "{e}");
    }

    #[test]
    fn bytes_after_the_end_are_ignored_and_cuts_are_errors() {
        let data = b">a\nACGT\n".repeat(20_000);
        let z = bgzf_of(&data);
        for tail in [&b"garbage after the end"[..], &[0u8; 100][..], b"\x1f"] {
            let t = [&z[..], tail].concat();
            for r in both_ways(&t) {
                let r = r.map(|v| v == data);
                // a lone 0x1f could start a member: cut, so an error
                assert_eq!(r.is_ok(), tail != b"\x1f", "{tail:?}");
                if let Ok(same) = r {
                    assert!(same);
                }
            }
        }
        // cut anywhere inside a block: an error naming the block
        let starts = scan_blocks_of(&z);
        for cut in [5, 12, 17, 30, z.len() - 30, z.len() - 1] {
            let block = starts
                .iter()
                .rev()
                .find(|&&s| s < cut)
                .copied()
                .unwrap_or(0);
            for r in both_ways(&z[..cut]) {
                let e = r.unwrap_err().to_string();
                assert!(
                    e.contains(&format!("truncated: the block at byte {block} is cut off")),
                    "cut {cut}: {e}"
                );
            }
        }
    }

    /// A file of its own (tests run in parallel), removed when dropped.
    struct TempFile(std::path::PathBuf);

    impl TempFile {
        fn of(z: &[u8]) -> TempFile {
            static N: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
            let p = std::env::temp_dir().join(format!(
                "mmft-bgzf-rv-{}-{}",
                std::process::id(),
                N.fetch_add(1, Ordering::Relaxed)
            ));
            std::fs::write(&p, z).unwrap();
            TempFile(p)
        }
    }

    impl Drop for TempFile {
        fn drop(&mut self) {
            let _ = std::fs::remove_file(&self.0);
        }
    }

    /// BGZF blocks holding `data` cut at `sizes` (0 makes an empty block),
    /// without an EOF marker.
    fn blocks_of(data: &[u8], sizes: &[usize]) -> Vec<u8> {
        let mut c = Compressor::new(CompressionLvl::default());
        let (mut z, mut at) = (Vec::new(), 0);
        for &n in sizes {
            compress_block(&mut c, &data[at..at + n], &mut z).unwrap();
            at += n;
        }
        assert_eq!(at, data.len());
        z
    }

    /// Every block of `z`, empty ones too, as (compressed offset,
    /// uncompressed offset, data size), then (z.len(), total, 0) for the end.
    fn all_blocks(z: &[u8]) -> Vec<(u64, u64, u64)> {
        let (mut c, mut u, mut out, mut scratch) = (0u64, 0u64, Vec::new(), Vec::new());
        let mut r = io::Cursor::new(z);
        while let Next::Block(b, size) = read_block(&mut r, &mut scratch, c).unwrap() {
            out.push((c, u, b.isize as u64));
            c += size;
            u += b.isize as u64;
        }
        out.push((z.len() as u64, u, 0));
        out
    }

    fn lines(n: usize, seed: u64) -> Vec<u8> {
        let mut rng = crate::util::Rng::new(seed);
        (0..n)
            .flat_map(|i| {
                let w = rng.below(60) as usize;
                format!("chr{}\t{i}\t{}\t{}\n", i % 7, i + w, "ACGT".repeat(w % 9)).into_bytes()
            })
            .collect()
    }

    #[test]
    fn read_virtual_matches_read_at_and_the_data() {
        let mut rng = crate::util::Rng::new(7);
        // ParWriter's full blocks; and blocks of random sizes, empty ones
        // among them, then a second BGZF file after the first's EOF marker
        let a = lines(60_000, 1);
        let b = lines(20_000, 2);
        let cut = |d: &[u8], rng: &mut crate::util::Rng| {
            let mut sizes = Vec::new();
            let mut left = d.len();
            while left > 0 {
                let n = if rng.below(5) == 0 {
                    0
                } else {
                    (1 + rng.below(BLOCK_DATA as u64)) as usize
                };
                sizes.push(n.min(left));
                left -= n.min(left);
            }
            blocks_of(d, &sizes)
        };
        let mut two = cut(&a, &mut rng);
        two.extend_from_slice(&EOF_BLOCK);
        two.extend(cut(&b, &mut rng));
        two.extend_from_slice(&EOF_BLOCK);
        for (z, data) in [(bgzf_of(&a), a.clone()), (two, [&a[..], &b[..]].concat())] {
            let f = TempFile::of(&z);
            let blocks = all_blocks(&z);
            assert!(blocks.len() > 10 && blocks.iter().any(|b| b.2 == 0));
            let n = data.len() as u64;
            // a random one of the virtual offsets of uncompressed position p:
            // its block, or the end of an earlier one, or empty blocks there
            let virt = |p: u64, rng: &mut crate::util::Rng| {
                let at: Vec<_> = blocks
                    .iter()
                    .filter(|b| b.1 <= p && p <= b.1 + b.2)
                    .collect();
                let b = at[rng.below(at.len() as u64) as usize];
                virtual_offset(b.0, (p - b.1) as u16)
            };
            let gzi = Arc::new(scan_blocks(&f.0).unwrap());
            let mut bare = RandomReader::open_unindexed(&f.0).unwrap();
            let mut listed = RandomReader::open(&f.0, gzi).unwrap();
            // positions at block boundaries a third of the time, where a
            // virtual offset can be written more than one way
            let pos = |lo: u64, rng: &mut crate::util::Rng| {
                let k = rng.below(blocks.len() as u64) as usize;
                if rng.below(3) == 0 && blocks[k].1 >= lo {
                    blocks[k].1
                } else {
                    lo + rng.below((n - lo).min(100_000) + 1)
                }
            };
            let mut ends = 0;
            for _ in 0..600 {
                let p = pos(0, &mut rng);
                let q = pos(p, &mut rng);
                let beg = virt(p, &mut rng);
                let end = if q == p { beg } else { virt(q, &mut rng) };
                ends += (q > p && split_virtual(end).1 == 0) as usize;
                let want = &data[p as usize..q as usize];
                let mut got = Vec::new();
                bare.read_virtual(beg, end, &mut got).unwrap();
                assert!(got == want, "unindexed {p}..{q} = {beg}..{end}");
                got.clear();
                listed.read_virtual(beg, end, &mut got).unwrap();
                assert!(got == want, "listed {p}..{q} = {beg}..{end}");
                got.clear();
                listed.read_at(p, (q - p) as usize, &mut got).unwrap();
                assert!(got == want, "read_at {p}..{q}");
            }
            assert!(ends > 30, "too few chunks end at a block start: {ends}");
        }
    }

    #[test]
    fn read_virtual_edges() {
        let data = lines(200, 3);
        assert!(data.len() > 3000);
        let mut z = blocks_of(&data[..3000], &[1000, 0, 2000]);
        z.extend_from_slice(&EOF_BLOCK);
        let gz_at = z.len() as u64;
        z.extend(gzip_of(&data[3000..], None));
        let f = TempFile::of(&z);
        let b = all_blocks(&z);
        let (c0, c1, c2, eof) = (b[0].0, b[1].0, b[2].0, b[3].0);
        assert_eq!((b[0].2, b[1].2, b[2].2, b[3].2), (1000, 0, 2000, 0));
        let v = virtual_offset;
        let mut r = RandomReader::open_unindexed(&f.0).unwrap();
        let mut read = |beg, end| {
            let mut out = b"kept".to_vec();
            let res = r.read_virtual(beg, end, &mut out);
            match res {
                Ok(()) => Ok(out[4..].to_vec()),
                Err(e) => {
                    assert_eq!(out, b"kept", "an error leaves `out` as it was");
                    Err(e.to_string())
                }
            }
        };
        // from the end of a block, across an empty one
        assert_eq!(read(v(c0, 1000), v(c2, 500)).unwrap(), &data[1000..1500]);
        // to the end of a block, written either way
        for end in [v(c0, 1000), v(c1, 0), v(c2, 0)] {
            assert_eq!(read(v(c0, 10), end).unwrap(), &data[10..1000]);
        }
        // to the EOF marker, or the end of the BGZF data
        assert_eq!(read(v(c2, 0), v(eof, 0)).unwrap(), &data[1000..3000]);
        assert_eq!(read(v(c2, 0), v(gz_at, 0)).unwrap(), &data[1000..3000]);
        assert_eq!(read(v(c1, 0), v(c2, 2000)).unwrap(), &data[1000..3000]);
        // nothing, without reading
        assert_eq!(read(v(c2, 7), v(c2, 7)).unwrap(), b"");
        assert_eq!(read(v(999_999, 0), v(999_999, 0)).unwrap(), b"");
        // end before start
        let e = read(v(c2, 5), v(c2, 4)).unwrap_err();
        assert!(e.contains("before it starts"), "{e}");
        // offsets past the end of their block
        let e = read(v(c0, 1001), v(c2, 0)).unwrap_err();
        assert!(
            e.contains(&format!("virtual offset {} ", v(c0, 1001))),
            "{e}"
        );
        assert!(
            e.contains("past the end of its block, which holds 1000 bytes"),
            "{e}"
        );
        let e = read(v(c0, 0), v(c2, 2001)).unwrap_err();
        assert!(
            e.contains(&format!("virtual offset {} ", v(c2, 2001))),
            "{e}"
        );
        // an end inside a block, a start that isn't at one, a gzip member
        let e = read(v(c0, 0), v(c2 + 5, 0)).unwrap_err();
        assert!(e.contains("isn't at a BGZF block"), "{e}");
        let e = read(v(c0 + 5, 0), v(c2, 0)).unwrap_err();
        assert!(
            e.contains(&format!("no BGZF block at byte {}", c0 + 5)),
            "{e}"
        );
        let e = read(v(gz_at, 0), v(gz_at, 5)).unwrap_err();
        assert!(e.contains(&format!("no BGZF block at byte {gz_at}")), "{e}");
        // past the end of the file
        let n = z.len() as u64;
        let e = read(v(n, 0), v(n + 100, 0)).unwrap_err();
        assert!(e.contains("read past the end of the BGZF data"), "{e}");
        // and the cache still serves the right block afterwards
        assert_eq!(read(v(c0, 0), v(c0, 3)).unwrap(), &data[..3]);
        // no block list: no reading by uncompressed offset
        let e = r.read_at(0, 3, &mut Vec::new()).unwrap_err();
        assert_eq!(e.kind(), io::ErrorKind::InvalidInput);
        assert!(e.to_string().contains("read_virtual"), "{e}");
    }

    /// The compressed offsets of the blocks of `z`.
    fn scan_blocks_of(z: &[u8]) -> Vec<usize> {
        let (mut at, mut out, mut scratch) = (0usize, Vec::new(), Vec::new());
        let mut r = io::Cursor::new(z);
        while let Next::Block(_, size) = read_block(&mut r, &mut scratch, at as u64).unwrap() {
            out.push(at);
            at += size as usize;
        }
        out
    }
}
