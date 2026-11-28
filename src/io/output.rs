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

    /// Writes a float with `prec` decimals.
    #[inline]
    pub fn float(&mut self, x: f64, prec: usize) -> io::Result<()> {
        write!(self, "{x:.prec$}")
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
