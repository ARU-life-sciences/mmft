//! Buffered output to stdout or a file (`.gz`/`.bgz` = parallel BGZF).

use super::bgzf::ParWriter;
use anyhow::{Context, Result};
use std::fs::File;
use std::io::{self, Write};
use std::path::Path;

const CAP: usize = 1 << 20;

enum Sink {
    Plain(Box<dyn Write>),
    Bgzf(ParWriter),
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
            self.put(line)?;
            self.byte(b'\n')?;
        }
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
