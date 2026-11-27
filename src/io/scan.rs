//! Parallel per-record scans of FASTA: length, base composition and N runs
//! for every record, using every core (for `len`, `stats`, `gc`, `comp`,
//! `gaps`, ...).
//!
//! The input is cut into chunks at arbitrary byte positions, ignoring
//! records: memory-mapped files in 4 MiB pieces, BGZF by decompressed job
//! (scanned by the thread that inflated it, while it is in cache), streams
//! in 4 MiB reads. Each chunk is summarised on its own (`scan_chunk`): its
//! first partial line, the sequence before its first header, and every
//! record that starts in it. The summaries are then stitched together in
//! order (`Merger`), joining sequences, headers and N runs that cross chunk
//! boundaries. FASTQ and inputs that don't start with `>` go through the
//! ordinary reader instead, with the same results.

use super::bgzf;
use super::fasta::Reader;
use super::input::{self, Compression};
use crate::seq::{self, Comp};
use anyhow::{bail, Context, Result};
use memchr::memchr;
use std::fs::File;
use std::io::{self, Read};
use std::path::Path;

/// What to compute per record (the length always is).
#[derive(Clone, Copy, Debug, Default)]
pub struct Want {
    /// base composition
    pub comp: bool,
    /// runs of N (implies composition, used to skip N-free blocks)
    pub runs: bool,
    /// line layout (for building indexes)
    pub lines: bool,
}

/// One finished record.
pub struct RecInfo<'a> {
    pub head: &'a [u8],
    /// bases: sequence bytes other than `\n`/`\r`
    pub len: u64,
    pub comp: &'a Comp,
    /// runs of N/n as half-open base ranges, in order
    pub runs: &'a [(u64, u64)],
    /// stream offset of the first sequence byte
    pub offset: u64,
    /// the sequence's lines (`Want::lines`)
    pub lines: &'a LineSum,
}

/// The lines of a stretch of sequence, as a mergeable summary: its first
/// line (which may continue an earlier stretch's last), later complete
/// lines as runs of identical (bases, bytes) lines, and the unfinished
/// last line. A record that can be indexed has at most three runs (full
/// lines, one short line, blank lines), so more marks it `bad`.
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
        if !o.has_nl {
            self.frag.0 += o.frag.0;
            self.frag.1 += o.frag.1;
            return;
        }
        self.close_line(o.head.0, o.head.1);
        for &(b, w, n) in &o.runs {
            self.push_run(b, w, n);
        }
        self.frag = o.frag;
        self.bad |= o.bad;
    }

    /// Adds raw bytes `b` (no headers) to the summary.
    fn scan(&mut self, b: &[u8]) {
        let (mut start, mut cr_start) = (0usize, 0usize);
        let cr = seq::line_ends(b, |p, cr_here| {
            let w = p + 1 - start;
            self.close_line((w - 1 - (cr_here - cr_start)) as u64, w as u64);
            start = p + 1;
            cr_start = cr_here;
        });
        let w = b.len() - start;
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
const CHUNK: usize = 4 << 20;

impl Seg {
    /// Adds raw sequence bytes (line breaks allowed) that follow this segment.
    fn add(&mut self, b: &[u8], want: Want) {
        if want.lines {
            self.lines.scan(b);
        }
        if !(want.comp || want.runs) {
            self.bases += (b.len() - seq::count_newlines(b)) as u64;
            return;
        }
        for blk in b.chunks(BLOCK) {
            let mut c = Comp::default();
            seq::composition(blk, &mut c);
            if want.runs && c.n > 0 {
                n_runs(blk, self.bases, &mut self.runs);
            }
            self.bases += blk.len() as u64 - c.nl;
            self.comp.add(&c);
        }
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

/// Appends the N runs of raw bytes `b`, whose first base is at `pos`; a run
/// touching the previous one (ending at `pos`) extends it.
fn n_runs(b: &[u8], mut pos: u64, runs: &mut Vec<(u64, u64)>) {
    let mut i = 0;
    while let Some(k) = memchr::memchr2(b'N', b'n', &b[i..]) {
        pos += (k - seq::count_newlines(&b[i..i + k])) as u64;
        i += k;
        let start = pos;
        while i < b.len() {
            let x = b[i];
            if x | 0x20 == b'n' {
                pos += 1;
            } else if x != b'\n' && x != b'\r' {
                break;
            }
            i += 1;
        }
        match runs.last_mut() {
            Some(l) if l.1 == start => l.1 = pos,
            _ => runs.push((start, pos)),
        }
    }
}

struct Part {
    head: Vec<u8>,
    /// the header line continues into the next chunk
    open: bool,
    /// where the sequence starts in the chunk (if the header ended in it)
    seq_start: usize,
    seg: Seg,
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
            let mut head = d[i + 1..hend].to_vec();
            if !open && head.last() == Some(&b'\r') {
                head.pop();
            }
            cs.parts.push(Part {
                head,
                open,
                seq_start: hend + 1,
                seg: Seg::default(),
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
        let seg = match cs.parts.last_mut() {
            Some(p) => &mut p.seg,
            None => &mut cs.lead,
        };
        seg.add(&d[i..stop], want);
        i = stop;
    }
    cs
}

/// Not FASTA from its first byte: use the ordinary reader instead.
#[derive(Debug)]
struct Fallback;

impl std::fmt::Display for Fallback {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str("input needs the sequential reader")
    }
}

impl std::error::Error for Fallback {}

struct Acc {
    head: Vec<u8>,
    open: bool,
    offset: u64,
    seg: Seg,
}

/// Stitches chunk summaries together, in order, into records.
struct Merger<F> {
    want: Want,
    cur: Option<Acc>,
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
            cur: None,
            prev: b'\n',
            first: true,
            off: 0,
            f,
        }
    }

    fn emit(&mut self) -> Result<()> {
        if let Some(a) = self.cur.take() {
            (self.f)(&RecInfo {
                head: &a.head,
                len: a.seg.bases,
                comp: &a.seg.comp,
                runs: &a.seg.runs,
                offset: a.offset,
                lines: &a.seg.lines,
            })?;
        }
        Ok(())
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
            let Some(acc) = self.cur.as_mut() else {
                bail!("internal error: sequence before the first record");
            };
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
        for p in cs.parts {
            self.emit()?;
            self.cur = Some(Acc {
                head: p.head,
                open: p.open,
                offset: off + p.seq_start as u64,
                seg: p.seg,
            });
        }
        Ok(())
    }
}

/// Calls `f` for every record of `path` (`None`/`-` = stdin), in order,
/// scanning on `threads` cores where the input allows it.
pub fn records<F>(path: Option<&Path>, threads: usize, want: Want, f: F) -> Result<()>
where
    F: FnMut(&RecInfo) -> Result<()>,
{
    let mut f = f;
    match parallel(path, threads, want, &mut f) {
        Err(e) if e.is::<Fallback>() => {}
        r => return r,
    }
    sequential(input::open_reader(path, threads)?, want, f)
}

/// The ordinary reader (FASTQ, odd starts).
fn sequential<F>(mut r: Reader, want: Want, mut f: F) -> Result<()>
where
    F: FnMut(&RecInfo) -> Result<()>,
{
    let mut head = Vec::new();
    while let Some(fmt) = r.next_header(&mut head)? {
        let mut seg = Seg::default();
        r.stream_seq(fmt, |c| {
            seg.add(c, want);
            Ok(())
        })?;
        f(&RecInfo {
            head: &head,
            len: seg.bases,
            comp: &seg.comp,
            runs: &seg.runs,
            offset: r.seq_offset(),
            lines: &seg.lines,
        })?;
    }
    Ok(())
}

fn parallel<F>(path: Option<&Path>, threads: usize, want: Want, f: F) -> Result<()>
where
    F: FnMut(&RecInfo) -> Result<()>,
{
    let mut m = Merger::new(want, f);
    if let Some(p) = path.filter(|p| p.as_os_str() != "-") {
        let file = File::open(p).with_context(|| format!("cannot open {}", p.display()))?;
        match input::file_compression(p)? {
            Compression::Plain if file.metadata()?.is_file() => {
                // Safety: read-only map; as elsewhere, the file is assumed
                // not to be truncated while it is read.
                if let Ok(map) = unsafe { memmap2::Mmap::map(&file) } {
                    if map.first() != Some(&b'>') {
                        return Err(Fallback.into());
                    }
                    return mapped(&map, threads, &mut m).and_then(|_| m.emit());
                }
            }
            Compression::Bgzf => {
                bgzf::par_map(
                    Box::new(file),
                    threads,
                    |d| scan_chunk(d, true, want),
                    |d, cs| m.push(cs, d),
                )?;
                return m.emit();
            }
            _ => {}
        }
    }
    // a stream: read the first chunk here, to fall back before starting
    let (mut src, _) = input::open(path, threads)?;
    let mut first = Vec::new();
    read_chunk(&mut src, &mut first)?;
    if first.first() != Some(&b'>') {
        let r = Reader::new(Box::new(io::Cursor::new(first).chain(src)));
        return sequential(r, want, |r| (m.f)(r));
    }
    let mut pending = Some(first);
    let mut prev = b'\n';
    // chunk buffers go back to the producer once merged
    let pool: std::sync::Mutex<Vec<Vec<u8>>> = Default::default();
    let pool = &pool;
    crate::par::ordered(
        threads,
        move || -> Result<Option<(Vec<u8>, bool)>> {
            let d = match pending.take() {
                Some(d) => d,
                None => {
                    let mut d = pool.lock().unwrap().pop().unwrap_or_default();
                    read_chunk(&mut src, &mut d)?;
                    d
                }
            };
            if d.is_empty() {
                return Ok(None);
            }
            let ls = prev == b'\n';
            prev = d[d.len() - 1];
            Ok(Some((d, ls)))
        },
        || (),
        |_, (d, ls)| {
            let cs = scan_chunk(&d, ls, want);
            (d, cs)
        },
        |(d, cs)| {
            m.push(cs, &d)?;
            pool.lock().unwrap().push(d);
            Ok(())
        },
    )?;
    m.emit()
}

/// Replaces `v` with up to CHUNK bytes (fewer only at the end).
fn read_chunk(r: &mut dyn Read, v: &mut Vec<u8>) -> io::Result<()> {
    v.clear();
    r.take(CHUNK as u64).read_to_end(v)?;
    Ok(())
}

/// A memory-mapped plain file, in CHUNK pieces. Pages are handed back to
/// the kernel once scanned, so memory stays small.
fn mapped<F>(map: &memmap2::Mmap, threads: usize, m: &mut Merger<F>) -> Result<()>
where
    F: FnMut(&RecInfo) -> Result<()>,
{
    #[cfg(unix)]
    let _ = map.advise(memmap2::Advice::Sequential);
    let n = map.len();
    let mut k = 0usize;
    let want = m.want;
    crate::par::ordered(
        threads,
        move || -> Result<Option<(usize, usize)>> {
            let s = k * CHUNK;
            k += 1;
            Ok((s < n).then(|| (s, (s + CHUNK).min(n))))
        },
        || (),
        |_, (s, e)| {
            let ls = s == 0 || map[s - 1] == b'\n';
            let cs = scan_chunk(&map[s..e], ls, want);
            #[cfg(unix)]
            // Safety: read-only file-backed map; dropped pages are re-read
            // from the page cache if touched again (by the merge).
            unsafe {
                let _ = map.unchecked_advise_range(memmap2::UncheckedAdvice::DontNeed, s, e - s);
            }
            (s, e, cs)
        },
        |(s, e, cs)| m.push(cs, &map[s..e]),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    type Rec = (Vec<u8>, u64, Comp, Vec<(u64, u64)>, u64, LineSum);

    fn serial(data: &[u8], want: Want) -> Vec<Rec> {
        let mut v = vec![];
        let r = Reader::new(Box::new(io::Cursor::new(data.to_vec())));
        sequential(r, want, |r| {
            v.push((
                r.head.to_vec(),
                r.len,
                *r.comp,
                r.runs.to_vec(),
                r.offset,
                r.lines.clone(),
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
        let data: &[u8] = b">a desc\nACGTNN\nNNac\r\n>b\n\n>c x\r\nNNNN\nnnA>GT\n>d\n>e long header here\nAC\nGTNNNNNNNNNNNNNNNNNNNNNN\nNA\n";
        for want in [
            Want::default(),
            Want {
                comp: true,
                runs: true,
                lines: true,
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
}
