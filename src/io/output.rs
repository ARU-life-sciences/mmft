//! Buffered output to stdout or a file (`.gz`/`.bgz` = parallel BGZF).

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

/// Line-wrapping state for sequence written in pieces (`Out::put_wrapped`).
pub struct Wrapping {
    pub width: usize,
    col: usize,
    any: bool,
}

impl Wrapping {
    pub fn new(width: usize) -> Self {
        Wrapping {
            width,
            col: 0,
            any: false,
        }
    }
}

pub struct Out {
    buf: Vec<u8>,
    sink: Sink,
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

pub fn is_compressed_name(p: &Path) -> bool {
    matches!(
        p.extension().and_then(|e| e.to_str()),
        Some("gz") | Some("bgz") | Some("bgzf")
    )
}

impl Out {
    /// `None` or `-` = stdout. Names ending `.gz`/`.bgz` are BGZF-compressed.
    pub fn open(path: Option<&Path>, threads: usize) -> Result<Out> {
        let sink = match path {
            None => Sink::Plain(raw_stdout()),
            Some(p) if p.as_os_str() == "-" => Sink::Plain(raw_stdout()),
            Some(p) => {
                let f =
                    File::create(p).with_context(|| format!("cannot create {}", p.display()))?;
                if is_compressed_name(p) {
                    Sink::Bgzf(ParWriter::new(Box::new(f), threads, 6))
                } else {
                    Sink::Plain(Box::new(f))
                }
            }
        };
        Ok(Out {
            buf: Vec::with_capacity(CAP),
            sink,
        })
    }

    fn sink_write(&mut self, b: &[u8]) -> io::Result<()> {
        match &mut self.sink {
            Sink::Plain(w) => w.write_all(b),
            Sink::Bgzf(w) => w.write_all(b),
        }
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

    #[inline]
    pub fn byte(&mut self, b: u8) -> io::Result<()> {
        if self.buf.len() == CAP {
            self.flush_buf()?;
        }
        self.buf.push(b);
        Ok(())
    }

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
    /// continuing the line `wrap` was left on. End with `end_wrapped`.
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
        self.flush_buf()?;
        match &mut self.sink {
            Sink::Plain(w) => w.flush(),
            Sink::Bgzf(w) => w.finish(),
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
    use super::fixed;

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
