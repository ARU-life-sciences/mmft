//! Opening inputs: files or stdin, plain, gzip, BGZF or zstd (sniffed from
//! the magic bytes, not the file name).

use super::bgzf;
use super::progress::{self, Counter, Hook};
use anyhow::{bail, Context, Result};
use std::fs::File;
use std::io::{self, IsTerminal, Read};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{sync_channel, Receiver};
use std::sync::Arc;
use std::thread;

/// How a file is compressed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Compression {
    /// not compressed
    Plain,
    /// gzip (one or more members) that isn't BGZF
    Gzip,
    /// BGZF (`bgzip`, htslib): read on several threads, and indexable
    Bgzf,
    /// zstd (one or more frames): read on one thread, in the background.
    /// Needs the `zstd` feature (on by default) to be read.
    Zstd,
}

/// Whether `head` starts a zstd frame, or a skippable frame (which `pzstd`
/// writes first).
fn is_zstd(head: &[u8]) -> bool {
    head.starts_with(&[0x28, 0xb5, 0x2f, 0xfd])
        || (head.len() >= 4 && head[0] & 0xf0 == 0x50 && head[1..4] == [0x2a, 0x4d, 0x18])
}

/// Reads a source on a background thread in large chunks, so decompression
/// (or slow network-filesystem reads) overlaps with parsing.
#[doc(hidden)]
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

/// Compression from the first bytes of a stream (18 are enough for BGZF).
/// Other compressed formats (bzip2, xz) are an error that names them, and
/// so is zstd without the `zstd` feature.
///
/// ```
/// use mmft::io::input::{detect, Compression};
///
/// assert_eq!(detect(b">chr1\nACGT\n")?, Compression::Plain);
/// assert_eq!(detect(&[0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 3])?, Compression::Gzip);
/// assert_eq!(detect(&mmft::io::bgzf::EOF_BLOCK)?, Compression::Bgzf);
/// assert!(detect(b"BZh91AY&SY").is_err());
/// # Ok::<(), anyhow::Error>(())
/// ```
pub fn detect(head: &[u8]) -> Result<Compression> {
    if head.len() >= 2 && head[0] == 0x1f && head[1] == 0x8b {
        return Ok(if bgzf::is_bgzf(head) {
            Compression::Bgzf
        } else {
            Compression::Gzip
        });
    }
    if is_zstd(head) {
        if cfg!(feature = "zstd") {
            return Ok(Compression::Zstd);
        }
        bail!("zstd input needs mmft built with the `zstd` feature; or decompress with `zstd -dc` and pipe it in");
    }
    if head.starts_with(b"BZh") {
        bail!("bzip2 input is not supported; decompress with `bzip2 -dc` and pipe it in");
    }
    if head.starts_with(&[0xfd, b'7', b'z', b'X', b'Z', 0]) {
        bail!("xz input is not supported; decompress with `xz -dc` and pipe it in");
    }
    Ok(Compression::Plain)
}

/// A zstd stream decoded on a background thread: every frame in turn,
/// skippable ones skipped, and windows up to `zstd --long=31`'s.
#[cfg(feature = "zstd")]
fn zstd_stream(src: Box<dyn Read + Send>) -> Result<Box<dyn Read + Send>> {
    let mut z =
        zstd::stream::read::Decoder::with_buffer(io::BufReader::with_capacity(1 << 20, src))
            .context("cannot start zstd decoding")?;
    z.window_log_max(31)?;
    Ok(Box::new(ThreadedReader::new(z, 1 << 21)))
}

#[cfg(not(feature = "zstd"))]
fn zstd_stream(_: Box<dyn Read + Send>) -> Result<Box<dyn Read + Send>> {
    unreachable!("detect rejects zstd without the feature")
}

/// Plain gzip from a stream: its members one after another, as flate2's
/// `MultiGzDecoder` reads them, except that bytes after the last member
/// that aren't another member end the input with a warning, as gzip does
/// (files are decoded by [`super::gzip`], which does the same).
struct GzStream {
    dec: Option<flate2::bufread::GzDecoder<io::BufReader<Box<dyn Read + Send>>>>,
}

impl Read for GzStream {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        use std::io::BufRead;
        loop {
            let Some(dec) = self.dec.as_mut() else {
                return Ok(0);
            };
            let n = dec.read(out)?;
            if n > 0 || out.is_empty() {
                return Ok(n);
            }
            // that member is done (its CRC checked): another, or the end
            let mut r = self.dec.take().expect("just used").into_inner();
            let buf = r.fill_buf()?;
            if buf.is_empty() {
                return Ok(0);
            }
            if buf[0] == 0x1f && (buf.len() == 1 || buf[1] == 0x8b) {
                self.dec = Some(flate2::bufread::GzDecoder::new(r));
                continue;
            }
            let (mut n, mut zero) = (0u64, true);
            loop {
                let b = r.fill_buf()?;
                if b.is_empty() {
                    break;
                }
                zero &= b.iter().all(|&x| x == 0);
                n += b.len() as u64;
                let l = b.len();
                r.consume(l);
            }
            // zero padding is allowed, as for files
            if !zero {
                super::inflate::warn_trailing(n);
            }
            return Ok(0);
        }
    }
}

/// Compression of a file on disk, from its first bytes.
pub fn file_compression(path: impl AsRef<Path>) -> Result<Compression> {
    let path = path.as_ref();
    let mut f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    detect(&sniff(&mut f, 18)?)
}

/// Opens `path` (`-` = stdin) as a decompressed byte stream,
/// with the compression found. BGZF is inflated on `threads` threads
/// ([`super::bgzf::ParReader`]), and so is a plain gzip file (its blocks
/// found by guessing and checked, so the output is always what one decoder
/// gives); gzip from stdin and zstd on one thread, in the background.
///
/// ```no_run
/// use std::io::Read;
///
/// let (mut src, comp) = mmft::io::input::open("reads.fq.gz", 4)?;
/// let mut text = Vec::new();
/// src.read_to_end(&mut text)?;
/// println!("{comp:?}: {} bytes uncompressed", text.len());
/// # Ok::<(), anyhow::Error>(())
/// ```
pub fn open(path: impl AsRef<Path>, threads: usize) -> Result<(Box<dyn Read + Send>, Compression)> {
    let path = path.as_ref();
    open_with(
        path,
        threads,
        progress::for_path(crate::util::not_dash(path)),
    )
}

/// [`open`], counting the file's bytes into `ctr` as they are read.
pub(crate) fn open_with(
    path: &Path,
    threads: usize,
    ctr: Option<Counter>,
) -> Result<(Box<dyn Read + Send>, Compression)> {
    let path = crate::util::not_dash(path);
    let threads = crate::util::threads_or_default(threads);
    let raw: Box<dyn Read + Send> = match path {
        None => Box::new(io::stdin()),
        Some(p) if p.as_os_str() == "-" => Box::new(io::stdin()),
        Some(p) => {
            let mut f = File::open(p).with_context(|| format!("cannot open {}", p.display()))?;
            let head = sniff(&mut f, 18)?;
            // a plain gzip file is decoded from a map, on `threads` threads
            if detect(&head)? == Compression::Gzip && f.metadata()?.is_file() {
                // Safety: read-only map; as elsewhere, the file is assumed
                // not to be truncated while it is read
                if let Ok(map) = unsafe { memmap2::Mmap::map(&f) } {
                    #[cfg(unix)]
                    let _ = map.advise(memmap2::Advice::Sequential);
                    let r = super::gzip::GzReader::counted(map, threads, ctr);
                    return Ok((Box::new(r), Compression::Gzip));
                }
            }
            Box::new(io::Cursor::new(head).chain(f))
        }
    };
    // counted below the decoder: bytes of the file as it is on disk
    let mut raw = progress::counted(raw, ctr.as_ref(), 0);
    let head = sniff(&mut raw, 18)?;
    let comp = detect(&head)?;
    let chained: Box<dyn Read + Send> = Box::new(io::Cursor::new(head).chain(raw));
    let r: Box<dyn Read + Send> = match comp {
        Compression::Plain => chained,
        Compression::Bgzf => Box::new(bgzf::ParReader::new(chained, threads)),
        Compression::Gzip => {
            let gz = GzStream {
                dec: Some(flate2::bufread::GzDecoder::new(
                    io::BufReader::with_capacity(1 << 20, chained),
                )),
            };
            Box::new(ThreadedReader::new(gz, 1 << 21))
        }
        Compression::Zstd => zstd_stream(chained)?,
    };
    Ok((r, comp))
}

/// Opens `path` (`-` = stdin) as a [`super::fasta::Reader`], with
/// BGZF inflated on `threads` threads (at most
/// [`super::bgzf::MAX_READER_THREADS`]). Uncompressed regular files are
/// memory-mapped, so records are read in place without copying (the file
/// must not be truncated while it is read). [`crate::open_with_threads`]
/// is this for a path.
pub fn open_reader(path: impl AsRef<Path>, threads: usize) -> Result<super::fasta::Reader> {
    let path = path.as_ref();
    open_reader_with(
        path,
        threads,
        progress::for_path(crate::util::not_dash(path)),
    )
}

/// [`open_reader`], counting the file's bytes into `ctr` as they are read.
pub(crate) fn open_reader_with(
    path: &Path,
    threads: usize,
    ctr: Option<Counter>,
) -> Result<super::fasta::Reader> {
    let path = crate::util::not_dash(path);
    let threads = crate::util::threads_or_default(threads);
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
                return Ok(Reader::from_mmap_counted(map, ctr));
            }
        }
    }
    let (src, comp) = open_with(crate::util::dash(path), threads, ctr.clone())?;
    let mut r = Reader::from_stream(src);
    r.set_progress(ctr);
    if let Some(p) = path.filter(|p| p.as_os_str() != "-") {
        if comp == Compression::Bgzf && std::fs::metadata(p)?.is_file() {
            r.set_bgzf(p);
        }
    }
    Ok(r)
}

/// How to open inputs: threads, and a progress hook. Make one, set what you
/// need, then open any number of files with it ([`open`](Self::open) for
/// records in order, [`open_raw`](Self::open_raw) for the decompressed
/// bytes, [`scan`](Self::scan) for per-record summaries on every thread).
///
/// The hook is passed the bytes of each file read so far, as they are on
/// disk (compressed bytes for gzip, BGZF and zstd), so with the files'
/// sizes as the total it gives a percentage and a time left. It is called
/// from the threads that read, a few times per MiB at most, and every
/// byte of a file is counted once, however it is read. With one hook for
/// several files, the counts add up across them:
///
/// ```no_run
/// use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
/// use std::sync::Arc;
///
/// let paths = ["reads_1.fq.gz", "reads_2.fq.gz"];
/// let total: u64 = paths.iter().map(|p| std::fs::metadata(p).map_or(0, |m| m.len())).sum();
/// let done = Arc::new(AtomicU64::new(0));
/// let d = Arc::clone(&done);
/// let mut opts = mmft::OpenOptions::new();
/// opts.threads(4).progress(move |n| {
///     d.fetch_add(n, Relaxed);
/// });
/// for p in paths {
///     let mut r = opts.open(p)?;
///     while let Some(rec) = r.next()? {
///         // ...
///     }
/// }
/// assert_eq!(done.load(Relaxed), total);
/// # Ok::<(), anyhow::Error>(())
/// ```
///
/// With [mm-io](https://docs.rs/mm-io)'s progress lines, the hook is
/// `move |n| p.add(n)` for `p = mmio::log::progress("reading", Some(total),
/// Unit::Bytes)` (a clone per file).
#[derive(Clone, Default)]
pub struct OpenOptions {
    threads: usize,
    progress: Option<Hook>,
}

impl std::fmt::Debug for OpenOptions {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("OpenOptions")
            .field("threads", &self.threads)
            .field("progress", &self.progress.is_some())
            .finish()
    }
}

impl OpenOptions {
    /// [`default_threads`](crate::default_threads) threads, no progress hook.
    pub fn new() -> Self {
        Self::default()
    }

    /// Threads to decompress (and, for [`scan`](Self::scan), to parse) on;
    /// 0 for [`default_threads`](crate::default_threads). As for
    /// [`open_with_threads`](crate::open_with_threads).
    pub fn threads(&mut self, threads: usize) -> &mut Self {
        self.threads = threads;
        self
    }

    /// Passes `f` the number of new bytes read from each file opened from
    /// now on (see above).
    pub fn progress(&mut self, f: impl Fn(u64) + Send + Sync + 'static) -> &mut Self {
        self.progress = Some(Arc::new(f));
        self
    }

    fn counter(&self, path: &Path) -> Option<Counter> {
        match &self.progress {
            Some(h) => Some(Counter::new(Arc::clone(h))),
            None => progress::for_path(crate::util::not_dash(path)),
        }
    }

    /// Opens `path` (`-` for stdin) to read its records in order, as
    /// [`open_with_threads`](crate::open_with_threads).
    pub fn open(&self, path: impl AsRef<Path>) -> Result<super::fasta::Reader> {
        let path = path.as_ref();
        open_reader_with(path, self.threads, self.counter(path))
    }

    /// Opens `path` (`-` for stdin) for its decompressed bytes, as [`open`].
    pub fn open_raw(&self, path: impl AsRef<Path>) -> Result<(Box<dyn Read + Send>, Compression)> {
        let path = path.as_ref();
        open_with(path, self.threads, self.counter(path))
    }

    /// Summarises each record of `path` on every thread, as
    /// [`scan`](crate::scan).
    pub fn scan<F>(&self, path: impl AsRef<Path>, want: super::scan::Want, f: F) -> Result<()>
    where
        F: FnMut(&super::scan::RecInfo) -> Result<()>,
    {
        let path = path.as_ref();
        super::scan::records_with(path, self.threads, want, self.counter(path), f)
    }
}

/// The inputs of a command: file paths, or stdin when none are given.
#[doc(hidden)]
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

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// A file of its own in the temp dir, removed when dropped.
    pub(crate) struct TempFile(pub PathBuf);

    impl TempFile {
        pub fn new(tag: &str, data: &[u8]) -> Self {
            static N: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
            let n = N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let name = format!("mmft-input-{}-{tag}-{n}", std::process::id());
            let p = std::env::temp_dir().join(name);
            std::fs::write(&p, data).unwrap();
            TempFile(p)
        }
    }

    impl Drop for TempFile {
        fn drop(&mut self) {
            let _ = std::fs::remove_file(&self.0);
        }
    }

    #[test]
    fn gzip_files_and_records() {
        use std::io::Write;
        let fa = b">a x\nACGTTGCA\nAC\n>b\nGGG\n".repeat(20_000);
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(6));
        e.write_all(&fa).unwrap();
        let z = e.finish().unwrap();
        let f = TempFile::new("gz", &z);
        for threads in [1, 4] {
            let (mut r, comp) = open(&f.0, threads).unwrap();
            assert_eq!(comp, Compression::Gzip);
            let mut got = Vec::new();
            r.read_to_end(&mut got).unwrap();
            assert!(got == fa);
            let mut rd = open_reader(&f.0, threads).unwrap();
            let mut n = 0;
            while rd.next().unwrap().is_some() {
                n += 1;
            }
            assert_eq!(n, 40_000);
        }
    }

    #[cfg(feature = "zstd")]
    #[test]
    fn zstd_frames_and_skippable_frames() {
        let a = b">a\nACGT\n".repeat(5000);
        let b = b">b\nTTGA\n".repeat(3000);
        // a skippable frame (as pzstd writes), then two frames
        let mut z = vec![0x50, 0x2a, 0x4d, 0x18, 3, 0, 0, 0, 1, 2, 3];
        z.extend(zstd::stream::encode_all(&a[..], 3).unwrap());
        z.extend(zstd::stream::encode_all(&b[..], 19).unwrap());
        assert_eq!(detect(&z).unwrap(), Compression::Zstd);
        assert_eq!(detect(&z[11..]).unwrap(), Compression::Zstd);
        let f = TempFile::new("zst", &z);
        let (mut r, comp) = open(&f.0, 2).unwrap();
        assert_eq!(comp, Compression::Zstd);
        let mut got = Vec::new();
        r.read_to_end(&mut got).unwrap();
        assert_eq!(got, [a.clone(), b].concat());
        // records come through the reader too
        let mut rd = open_reader(&f.0, 2).unwrap();
        let mut n = 0;
        while rd.next().unwrap().is_some() {
            n += 1;
        }
        assert_eq!(n, 8000);
        // a cut-off frame is an error, not a short read
        let cut = TempFile::new("zstcut", &z[..z.len() - 5]);
        let (mut r, _) = open(&cut.0, 1).unwrap();
        assert!(r.read_to_end(&mut Vec::new()).is_err());
    }
}
