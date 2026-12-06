//! Buffered output to stdout or a file (`.gz`/`.bgz` = parallel BGZF).
//!
//! ```
//! use mmft::Out;
//!
//! # let dir = std::env::temp_dir().join(format!("mmft-doc-out-{}", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! let fa = dir.join("out.fa.gz");
//! let mut out = Out::open(&fa, 4)?; // BGZF, on 4 threads
//! out.fasta(b"chr1 renamed", b"ACGTACGTAC", 4)?; // 4 bases per line
//! out.finish()?;
//! let mut r = mmft::open(&fa)?;
//! assert_eq!(r.next()?.unwrap().raw, b"ACGT\nACGT\nAC\n");
//!
//! // a table
//! let tsv = dir.join("gc.tsv");
//! let mut out = Out::open(&tsv, 1)?;
//! out.put(b"chr1\t")?;
//! out.num(10u64)?;
//! out.byte(b'\t')?;
//! out.float(0.41666, 3)?; // as format!("{:.3}") rounds, but faster
//! out.byte(b'\n')?;
//! out.finish()?;
//! assert_eq!(std::fs::read(&tsv)?, b"chr1\t10\t0.417\n");
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok::<(), anyhow::Error>(())
//! ```

use super::bgzf::ParWriter;
use anyhow::{Context, Result};
use std::fs::File;
use std::io::{self, Write};
use std::path::Path;

const CAP: usize = 1 << 20;
/// Spare capacity kept for `put_line`'s overlapping stores.
const SLACK: usize = 32;

/// Copies `n` bytes with 32-byte moves (the last one overlapping) when
/// `n >= 32`. Never reads outside `src[..n]` or writes outside `dst[..n]`.
#[inline(always)]
unsafe fn copy_short(src: *const u8, dst: *mut u8, n: usize) {
    use std::ptr::{read_unaligned, write_unaligned};
    if n < 32 {
        std::ptr::copy_nonoverlapping(src, dst, n);
        return;
    }
    let mut i = 0;
    while i + 32 <= n {
        write_unaligned(
            dst.add(i) as *mut [u8; 32],
            read_unaligned(src.add(i) as *const [u8; 32]),
        );
        i += 32;
    }
    if i < n {
        write_unaligned(
            dst.add(n - 32) as *mut [u8; 32],
            read_unaligned(src.add(n - 32) as *const [u8; 32]),
        );
    }
}

enum Sink {
    Plain(Box<dyn Write>),
    Bgzf(ParWriter),
}

/// Line-wrapping state for sequence written in pieces ([`Out::put_wrapped`]).
pub struct Wrapping {
    /// bases per line (0 = one line)
    pub width: usize,
    col: usize,
    any: bool,
}

impl Wrapping {
    /// The state at the start of a sequence.
    pub fn new(width: usize) -> Self {
        Wrapping {
            width,
            col: 0,
            any: false,
        }
    }
}

/// Buffered output of FASTA, FASTQ and tables, to stdout or a file; a file
/// name ending `.gz`, `.bgz` or `.bgzf` is written as BGZF on several
/// threads, so it can be indexed.
///
/// Writes collect in a 1 MiB buffer. Call [`Out::finish`] at the end: it
/// flushes, writes the BGZF end-of-file marker and reports errors. An `Out`
/// dropped without it (say, as an error propagates) still writes what it
/// holds, ignoring errors, but a BGZF file gets no end-of-file marker, so
/// htslib reports it as possibly truncated. After a failed write (a closed
/// pipe, a full disk) nothing more is written.
///
/// `Out` is also an [`io::Write`], for `write!`. See the [module
/// docs](self) for examples.
pub struct Out {
    buf: Vec<u8>,
    sink: Sink,
    /// neither finished nor failed: dropping it writes the buffer
    live: bool,
}

/// stdout as an unbuffered file descriptor: std's stdout is line-buffered,
/// which costs a scan for newlines on every write.
#[cfg(unix)]
fn raw_stdout() -> Box<dyn Write> {
    use std::mem::ManuallyDrop;
    use std::os::unix::io::FromRawFd;
    struct Fd(ManuallyDrop<File>);
    impl Write for Fd {
        fn write(&mut self, b: &[u8]) -> io::Result<usize> {
            self.0.write(b)
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }
    Box::new(Fd(ManuallyDrop::new(unsafe { File::from_raw_fd(1) })))
}

#[cfg(not(unix))]
fn raw_stdout() -> Box<dyn Write> {
    Box::new(io::stdout())
}

/// Whether [`Out::open`] writes `p` as BGZF (it ends `.gz`, `.bgz` or `.bgzf`).
pub fn is_compressed_name(p: impl AsRef<Path>) -> bool {
    let p = p.as_ref();
    matches!(
        p.extension().and_then(|e| e.to_str()),
        Some("gz") | Some("bgz") | Some("bgzf")
    )
}

impl Out {
    /// Writes to `path`, or stdout for `-`. Names ending `.gz`,
    /// `.bgz` or `.bgzf` are BGZF-compressed on `threads` threads (0 for
    /// [`crate::default_threads`]), at libdeflate level 6 (stdout never
    /// is compressed); [`Out::open_with_level`] sets the level.
    pub fn open(path: impl AsRef<Path>, threads: usize) -> Result<Out> {
        let path = crate::util::not_dash(path.as_ref());
        Self::open_with_level(crate::util::dash(path), threads, 6)
    }

    /// [`Out::open`] with BGZF at libdeflate `level`: 1 (fastest) to 12
    /// (smallest), or 0 for none (stored blocks); 6 is the default, and any
    /// other value means it.
    ///
    /// ```no_run
    /// // a big file to be read once: fast compression is plenty
    /// let mut out = mmft::Out::open_with_level("tmp.fa.gz", 0, 1)?;
    /// out.fasta(b"chr1", b"ACGT", 60)?;
    /// out.finish()?;
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn open_with_level(path: impl AsRef<Path>, threads: usize, level: i32) -> Result<Out> {
        let path = crate::util::not_dash(path.as_ref());
        let sink = match path {
            None => Sink::Plain(raw_stdout()),
            Some(p) if p.as_os_str() == "-" => Sink::Plain(raw_stdout()),
            Some(p) => {
                let f =
                    File::create(p).with_context(|| format!("cannot create {}", p.display()))?;
                if is_compressed_name(p) {
                    Sink::Bgzf(ParWriter::new(Box::new(f), threads, level))
                } else {
                    Sink::Plain(Box::new(f))
                }
            }
        };
        Ok(Out {
            buf: Vec::with_capacity(CAP),
            sink,
            live: true,
        })
    }

    /// Writes to `w` (uncompressed), e.g. a file or a socket.
    pub fn from_writer(w: Box<dyn Write>) -> Out {
        Out {
            buf: Vec::with_capacity(CAP),
            sink: Sink::Plain(w),
            live: true,
        }
    }

    fn sink_write(&mut self, b: &[u8]) -> io::Result<()> {
        let r = match &mut self.sink {
            Sink::Plain(w) => w.write_all(b),
            Sink::Bgzf(w) => w.write_all(b),
        };
        if r.is_err() {
            // after a failed write, more output would leave a gap
            self.live = false;
        }
        r
    }

    fn flush_buf(&mut self) -> io::Result<()> {
        if !self.buf.is_empty() {
            let buf = std::mem::take(&mut self.buf);
            let r = self.sink_write(&buf);
            self.buf = buf;
            self.buf.clear();
            r?;
        }
        Ok(())
    }

    /// Writes bytes as they are.
    #[inline]
    pub fn put(&mut self, b: &[u8]) -> io::Result<()> {
        if self.buf.len() + b.len() > CAP {
            self.flush_buf()?;
            if b.len() >= CAP {
                return self.sink_write(b);
            }
        }
        self.buf.extend_from_slice(b);
        Ok(())
    }

    /// Writes one byte.
    #[inline]
    pub fn byte(&mut self, b: u8) -> io::Result<()> {
        if self.buf.len() == CAP {
            self.flush_buf()?;
        }
        self.buf.push(b);
        Ok(())
    }

    /// Writes an integer in decimal (`itoa`; any primitive integer type).
    #[inline]
    pub fn num<N: itoa::Integer>(&mut self, n: N) -> io::Result<()> {
        let mut b = itoa::Buffer::new();
        self.put(b.format(n).as_bytes())
    }

    /// Writes a float with `prec` decimals, as `{x:.prec$}` does.
    #[inline]
    pub fn float(&mut self, x: f64, prec: usize) -> io::Result<()> {
        let mut b = [0u8; 64];
        match fixed(x, prec, &mut b) {
            Some(n) => self.put(&b[..n]),
            None => write!(self, "{x:.prec$}"),
        }
    }

    /// Writes a record from a clean (newline-free) sequence, wrapped at
    /// `width` bases per line (0 = one line).
    pub fn fasta(&mut self, head: &[u8], seq: &[u8], width: usize) -> io::Result<()> {
        self.byte(b'>')?;
        self.put(head)?;
        self.byte(b'\n')?;
        self.seq_lines(seq, width)
    }

    /// Writes a record header from parts: `>id` + optional ` desc`.
    pub fn header(&mut self, id: &[u8], desc: Option<&[u8]>) -> io::Result<()> {
        self.byte(b'>')?;
        self.put(id)?;
        if let Some(d) = desc {
            self.byte(b' ')?;
            self.put(d)?;
        }
        self.byte(b'\n')
    }

    /// Writes a clean sequence as lines of `width` bases (0 = one line),
    /// each ending in a newline; nothing for an empty sequence.
    pub fn seq_lines(&mut self, seq: &[u8], width: usize) -> io::Result<()> {
        if seq.is_empty() {
            return Ok(());
        }
        if width == 0 || seq.len() <= width {
            self.put(seq)?;
            return self.byte(b'\n');
        }
        for line in seq.chunks(width) {
            self.put_line(line)?;
        }
        Ok(())
    }

    /// Writes `>head` and a newline.
    pub fn header_line(&mut self, head: &[u8]) -> io::Result<()> {
        self.byte(b'>')?;
        self.put(head)?;
        self.byte(b'\n')
    }

    /// Writes sequence bases wrapped at `wrap.width` (0 = one line),
    /// continuing the line `wrap` was left on. End with
    /// [`Out::end_wrapped`]. With [`crate::Reader::next_header`], this
    /// rewraps sequences of any length in little memory:
    ///
    /// ```
    /// use mmft::io::output::{Out, Wrapping};
    ///
    /// # let dir = std::env::temp_dir().join(format!("mmft-doc-wrap-{}", std::process::id()));
    /// # std::fs::create_dir_all(&dir)?;
    /// # let path = dir.join("wrapped.fa");
    /// let fa = b">a\nACGTA\nCG\n>b\nTT\n".to_vec();
    /// let mut r = mmft::Reader::new(std::io::Cursor::new(fa));
    /// let mut out = Out::open(&path, 1)?;
    /// let (mut head, mut bases) = (Vec::new(), Vec::new());
    /// while let Some(fmt) = r.next_header(&mut head)? {
    ///     out.header_line(&head)?;
    ///     let mut wrap = Wrapping::new(3);
    ///     r.stream_seq(fmt, |chunk| {
    ///         bases.clear();
    ///         mmft::seq::strip_non_bases(chunk, &mut bases);
    ///         Ok(out.put_wrapped(&bases, &mut wrap)?)
    ///     })?;
    ///     out.end_wrapped(&mut wrap)?;
    /// }
    /// out.finish()?;
    /// assert_eq!(std::fs::read(&path)?, b">a\nACG\nTAC\nG\n>b\nTT\n");
    /// # std::fs::remove_dir_all(&dir)?;
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    #[inline]
    pub fn put_wrapped(&mut self, mut s: &[u8], wrap: &mut Wrapping) -> io::Result<()> {
        wrap.any |= !s.is_empty();
        let width = wrap.width;
        if width == 0 {
            return self.put(s);
        }
        while !s.is_empty() {
            let take = (width - wrap.col).min(s.len());
            if wrap.col + take == width {
                self.put_line(&s[..take])?;
                wrap.col = 0;
            } else {
                self.put(&s[..take])?;
                wrap.col += take;
            }
            s = &s[take..];
        }
        Ok(())
    }

    /// Writes `line` and a newline, copying with fixed-size moves rather
    /// than a `memcpy` call (lines are short and there are millions).
    #[inline]
    fn put_line(&mut self, line: &[u8]) -> io::Result<()> {
        let need = line.len() + 1;
        if self.buf.len() + need + SLACK > CAP {
            self.flush_buf()?;
            if need + SLACK > CAP {
                self.put(line)?;
                return self.byte(b'\n');
            }
        }
        let len = self.buf.len();
        // Safety: capacity is CAP and len + need + SLACK <= CAP, so writes
        // (which may run up to 32 bytes past the line) stay inside it; reads
        // stay inside `line`.
        unsafe {
            let dst = self.buf.as_mut_ptr().add(len);
            copy_short(line.as_ptr(), dst, line.len());
            *dst.add(line.len()) = b'\n';
            self.buf.set_len(len + need);
        }
        Ok(())
    }

    /// Ends a wrapped sequence: the same lines as `seq_lines` would write.
    pub fn end_wrapped(&mut self, wrap: &mut Wrapping) -> io::Result<()> {
        if wrap.col > 0 || (wrap.width == 0 && wrap.any) {
            self.byte(b'\n')?;
        }
        *wrap = Wrapping::new(wrap.width);
        Ok(())
    }

    /// Writes a record as read (raw sequence lines kept as they were).
    pub fn fasta_raw(&mut self, head: &[u8], raw: &[u8]) -> io::Result<()> {
        self.byte(b'>')?;
        self.put(head)?;
        self.byte(b'\n')?;
        if !raw.is_empty() {
            self.put(raw)?;
            if raw[raw.len() - 1] != b'\n' {
                self.byte(b'\n')?;
            }
        }
        Ok(())
    }

    /// Writes a FASTQ record (sequence and quality on one line each).
    pub fn fastq(&mut self, head: &[u8], seq: &[u8], qual: &[u8]) -> io::Result<()> {
        self.byte(b'@')?;
        self.put(head)?;
        self.byte(b'\n')?;
        self.put(seq)?;
        self.put(b"\n+\n")?;
        self.put(qual)?;
        self.byte(b'\n')
    }

    /// Flushes everything; for BGZF output also writes the EOF block.
    pub fn finish(mut self) -> io::Result<()> {
        self.live = false;
        self.flush_buf()?;
        match &mut self.sink {
            Sink::Plain(w) => w.flush(),
            Sink::Bgzf(w) => w.finish(),
        }
    }
}

impl Drop for Out {
    fn drop(&mut self) {
        // not finished: write what is buffered; a BGZF sink then writes its
        // last blocks as it drops, without the EOF marker
        if self.live {
            let _ = self.flush_buf();
            if let Sink::Plain(w) = &mut self.sink {
                let _ = w.flush();
            }
        }
    }
}

impl Write for Out {
    #[inline]
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        self.put(b)?;
        Ok(b.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.flush_buf()
    }
}

/// Writes `x` with `prec` decimals into `b` exactly as `format!("{x:.prec$}")`
/// does (the exact binary value, rounded half to even), several times
/// faster; returns the length, or None for what it leaves to `format!`
/// (not finite, more than 9 decimals, beyond about 1e19).
fn fixed(x: f64, prec: usize, b: &mut [u8; 64]) -> Option<usize> {
    if !x.is_finite() || prec > 9 {
        return None;
    }
    let bits = x.to_bits();
    let exp = ((bits >> 52) & 0x7ff) as i32;
    let frac = bits & ((1 << 52) - 1);
    // x = m * 2^e
    let (m, e) = if exp == 0 {
        (frac, -1074)
    } else {
        (frac | 1 << 52, exp - 1075)
    };
    let scale = 10u128.pow(prec as u32);
    let ms = m as u128 * scale; // < 2^83
    let q = if e >= 0 {
        if e > 40 {
            return None;
        }
        ms << e
    } else if e <= -100 {
        0 // below half a unit of the last decimal
    } else {
        let k = (-e) as u32;
        let (q, r, half) = (ms >> k, ms & ((1u128 << k) - 1), 1u128 << (k - 1));
        q + (r > half || (r == half && q & 1 == 1)) as u128
    };
    let (int, dec) = match u64::try_from(q) {
        Ok(q) => (q / scale as u64, q % scale as u64),
        Err(_) => (u64::try_from(q / scale).ok()?, (q % scale) as u64),
    };
    let mut n = 0;
    if bits >> 63 == 1 {
        b[0] = b'-';
        n = 1;
    }
    let mut num = itoa::Buffer::new();
    let s = num.format(int).as_bytes();
    b[n..n + s.len()].copy_from_slice(s);
    n += s.len();
    if prec > 0 {
        b[n] = b'.';
        let s = num.format(dec).as_bytes();
        b[n + 1..n + 1 + prec - s.len()].fill(b'0');
        b[n + 1 + prec - s.len()..n + 1 + prec].copy_from_slice(s);
        n += 1 + prec;
    }
    Some(n)
}

#[cfg(test)]
mod tests {
    use super::{fixed, Out, CAP};
    use crate::io::bgzf::{ParReader, EOF_BLOCK};
    use std::io::{self, Read, Write};
    use std::sync::{Arc, Mutex};

    /// Keeps what it is given; fails once more than `limit` bytes are asked.
    struct Shared(Arc<Mutex<Vec<u8>>>, usize);

    impl Write for Shared {
        fn write(&mut self, b: &[u8]) -> io::Result<usize> {
            let mut v = self.0.lock().unwrap();
            if v.len() + b.len() > self.1 {
                return Err(io::Error::other("full"));
            }
            v.extend_from_slice(b);
            Ok(b.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    fn shared(limit: usize) -> (Arc<Mutex<Vec<u8>>>, Box<Shared>) {
        let v = Arc::new(Mutex::new(Vec::new()));
        (Arc::clone(&v), Box::new(Shared(v, limit)))
    }

    /// Dropped unfinished, `Out` writes what it holds, unless a write failed.
    #[test]
    fn drop_writes_the_rest() {
        let (got, w) = shared(usize::MAX);
        let mut out = Out::from_writer(w);
        out.fasta(b"a", b"ACGT", 0).unwrap();
        drop(out);
        assert_eq!(*got.lock().unwrap(), b">a\nACGT\n");

        let (got, w) = shared(10);
        let mut out = Out::from_writer(w);
        assert!(out.put(&vec![b'A'; CAP + 100]).is_err());
        out.put(b"more").unwrap();
        drop(out);
        assert!(got.lock().unwrap().is_empty());
    }

    /// BGZF dropped unfinished: every byte, but no EOF marker.
    #[test]
    fn bgzf_drop_leaves_out_eof() {
        // several jobs and a partial one
        let data: Vec<u8> = (0..1_500_000u32).flat_map(|i| i.to_le_bytes()).collect();
        for finish in [true, false] {
            let (got, w) = shared(usize::MAX);
            let mut p = crate::io::bgzf::ParWriter::new(w, 3, 1);
            p.write_all(&data).unwrap();
            if finish {
                p.finish().unwrap();
            }
            drop(p);
            let z = got.lock().unwrap().clone();
            assert_eq!(z.ends_with(&EOF_BLOCK), finish);
            let mut back = Vec::new();
            ParReader::new(Box::new(io::Cursor::new(z)), 2)
                .read_to_end(&mut back)
                .unwrap();
            assert_eq!(back, data, "finish {finish}");
        }
    }

    fn check(x: f64) {
        let mut b = [0u8; 64];
        for prec in 0..=9 {
            let want = format!("{x:.prec$}");
            match fixed(x, prec, &mut b) {
                Some(n) => assert_eq!(std::str::from_utf8(&b[..n]).unwrap(), want, "{x:e} .{prec}"),
                None => assert!(x.abs() > 1e18 || !x.is_finite(), "{x:e} .{prec}"),
            }
        }
    }

    #[test]
    fn fixed_matches_format() {
        for x in [
            0.0,
            -0.0,
            0.5,
            1.5,
            2.5,
            -2.5,
            0.125,
            0.375,
            12.125,
            99.995,
            99.9951,
            1e-5,
            5e-10,
            4.9999999e-10,
            0.00049999,
            1e18,
            1.8e19,
            1e300,
            5e-324,
            f64::MIN_POSITIVE,
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            100.0,
            2.0f64.powi(62),
            2.0f64.powi(64),
        ] {
            check(x);
        }
        // exact ties at every precision, and ratios as the reports print them
        for j in 1..40 {
            for k in 0..64u64 {
                check(k as f64 / 2f64.powi(j));
                check(100.0 * k as f64 / 2f64.powi(j));
            }
        }
        let mut s = 0x9e3779b97f4a7c15u64;
        let mut next = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        for _ in 0..50_000 {
            let (a, b) = (next() % 1_000_000_007, next() % 1_000_000_007 + 1);
            check(a.min(b) as f64 / b as f64);
            check(100.0 * a as f64 / b as f64);
            check(f64::from_bits(next()));
        }
    }
}
