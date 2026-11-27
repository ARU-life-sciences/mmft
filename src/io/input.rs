//! Opening inputs: files or stdin, plain, gzip or BGZF (sniffed from the
//! magic bytes, not the file name).

use super::bgzf;
use anyhow::{bail, Context, Result};
use std::fs::File;
use std::io::{self, IsTerminal, Read};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{sync_channel, Receiver};
use std::thread;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Compression {
    Plain,
    Gzip,
    Bgzf,
}

/// Reads a source on a background thread in large chunks, so decompression
/// (or slow network-filesystem reads) overlaps with parsing.
pub struct ThreadedReader {
    rx: Receiver<io::Result<(Vec<u8>, usize)>>,
    back: std::sync::mpsc::SyncSender<Vec<u8>>,
    cur: Vec<u8>,
    len: usize,
    pos: usize,
    done: bool,
}

impl ThreadedReader {
    pub fn new<R: Read + Send + 'static>(mut inner: R, chunk: usize) -> Self {
        let (tx, rx) = sync_channel(3);
        let (back, back_rx) = sync_channel::<Vec<u8>>(4);
        thread::spawn(move || loop {
            let mut buf = back_rx.try_recv().unwrap_or_else(|_| vec![0u8; chunk]);
            let mut n = 0;
            let res = loop {
                if n == buf.len() {
                    break Ok(());
                }
                match inner.read(&mut buf[n..]) {
                    Ok(0) => break Ok(()),
                    Ok(k) => n += k,
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                    Err(e) => break Err(e),
                }
            };
            match res {
                Err(e) => {
                    let _ = tx.send(Err(e));
                    return;
                }
                Ok(()) if n == 0 => return,
                Ok(()) => {
                    if tx.send(Ok((buf, n))).is_err() {
                        return;
                    }
                }
            }
        });
        ThreadedReader {
            rx,
            back,
            cur: Vec::new(),
            len: 0,
            pos: 0,
            done: false,
        }
    }
}

impl Read for ThreadedReader {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        while self.pos == self.len {
            if self.done {
                return Ok(0);
            }
            if !self.cur.is_empty() {
                let _ = self.back.try_send(std::mem::take(&mut self.cur));
            }
            match self.rx.recv() {
                Ok(Ok((buf, n))) => {
                    self.cur = buf;
                    self.len = n;
                    self.pos = 0;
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
        let n = out.len().min(self.len - self.pos);
        out[..n].copy_from_slice(&self.cur[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

/// Reads up to `n` bytes (fewer only at EOF).
fn sniff<R: Read>(r: &mut R, n: usize) -> io::Result<Vec<u8>> {
    let mut v = vec![0u8; n];
    let mut got = 0;
    while got < n {
        match r.read(&mut v[got..]) {
            Ok(0) => break,
            Ok(k) => got += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    v.truncate(got);
    Ok(v)
}

pub fn detect(head: &[u8]) -> Result<Compression> {
    if head.len() >= 2 && head[0] == 0x1f && head[1] == 0x8b {
        return Ok(if bgzf::is_bgzf(head) {
            Compression::Bgzf
        } else {
            Compression::Gzip
        });
    }
    if head.starts_with(&[0x28, 0xb5, 0x2f, 0xfd]) {
        bail!("zstd input is not supported; decompress with `zstd -dc` and pipe it in");
    }
    if head.starts_with(b"BZh") {
        bail!("bzip2 input is not supported; decompress with `bzip2 -dc` and pipe it in");
    }
    if head.starts_with(&[0xfd, b'7', b'z', b'X', b'Z', 0]) {
        bail!("xz input is not supported; decompress with `xz -dc` and pipe it in");
    }
    Ok(Compression::Plain)
}

/// Compression of a file on disk, from its first bytes.
pub fn file_compression(path: &Path) -> Result<Compression> {
    let mut f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    detect(&sniff(&mut f, 18)?)
}

/// Opens `path` (`None` or `-` = stdin) as a decompressed byte stream.
pub fn open(path: Option<&Path>, threads: usize) -> Result<(Box<dyn Read + Send>, Compression)> {
    let mut raw: Box<dyn Read + Send> = match path {
        None => Box::new(io::stdin()),
        Some(p) if p.as_os_str() == "-" => Box::new(io::stdin()),
        Some(p) => Box::new(File::open(p).with_context(|| format!("cannot open {}", p.display()))?),
    };
    let head = sniff(&mut raw, 18)?;
    let comp = detect(&head)?;
    let chained: Box<dyn Read + Send> = Box::new(io::Cursor::new(head).chain(raw));
    let r: Box<dyn Read + Send> = match comp {
        Compression::Plain => chained,
        Compression::Bgzf => Box::new(bgzf::ParReader::new(chained, threads)),
        Compression::Gzip => {
            let gz =
                flate2::read::MultiGzDecoder::new(io::BufReader::with_capacity(1 << 20, chained));
            Box::new(ThreadedReader::new(gz, 1 << 21))
        }
    };
    Ok((r, comp))
}

/// Opens `path` (`None`/`-` = stdin) as a FASTA reader. Uncompressed regular
/// files are memory-mapped, so records are read in place without copying.
pub fn open_reader(path: Option<&Path>, threads: usize) -> Result<super::fasta::Reader> {
    use super::fasta::Reader;
    if let Some(p) = path.filter(|p| p.as_os_str() != "-") {
        let mut f = File::open(p).with_context(|| format!("cannot open {}", p.display()))?;
        let meta = f.metadata()?;
        if meta.is_file() && meta.len() > 0 && detect(&sniff(&mut f, 18)?)? == Compression::Plain {
            // Safety: the map is read-only; like other tools that mmap, we
            // assume the file isn't truncated while it is being read.
            if let Ok(map) = unsafe { memmap2::Mmap::map(&f) } {
                #[cfg(unix)]
                let _ = map.advise(memmap2::Advice::Sequential);
                return Ok(Reader::from_mmap(map));
            }
        }
    }
    let (src, _) = open(path, threads)?;
    Ok(Reader::new(src))
}

/// The inputs of a command: file paths, or stdin when none are given.
pub struct Inputs {
    paths: Vec<PathBuf>,
}

impl Inputs {
    pub fn new(paths: &[PathBuf]) -> Result<Self> {
        if paths.is_empty() && io::stdin().is_terminal() {
            bail!("no input: give FASTA file(s) as arguments, or pipe FASTA into stdin");
        }
        Ok(Inputs {
            paths: paths.to_vec(),
        })
    }

    /// Number of named inputs (0 = stdin).
    pub fn len(&self) -> usize {
        self.paths.len()
    }

    pub fn is_empty(&self) -> bool {
        self.paths.is_empty()
    }

    /// (label, path) for each input; stdin is labelled `-`.
    pub fn list(&self) -> Vec<(String, Option<PathBuf>)> {
        if self.paths.is_empty() {
            vec![("-".to_string(), None)]
        } else {
            self.paths
                .iter()
                .map(|p| {
                    if p.as_os_str() == "-" {
                        ("-".to_string(), None)
                    } else {
                        (p.display().to_string(), Some(p.clone()))
                    }
                })
                .collect()
        }
    }
}
