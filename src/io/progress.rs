//! How far a read has got through its input, in bytes of the file as it is
//! on disk (compressed bytes for gzip, BGZF and zstd), for progress lines.
//!
//! Each read path reports the offset it has got to; a `Counter` keeps the
//! highest offset seen and passes only the new bytes to its hook, so a file
//! that is partly read again (BGZF handed to workers, a scan that falls back
//! to the ordinary reader) or chunks merged by several threads still add up
//! to the file's size, once.
//!
//! Library users set a hook with [`crate::OpenOptions::progress`]. The `mmft`
//! binary sets [`set_default`] once, for its own input files.

use std::collections::HashMap;
use std::io::{self, Read};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::sync::{Arc, Mutex, OnceLock};

/// What progress is passed to: the number of new bytes read.
pub(crate) type Hook = Arc<dyn Fn(u64) + Send + Sync>;

/// The bytes of one opened input read so far, passed on to a hook.
#[derive(Clone)]
pub(crate) struct Counter {
    hook: Hook,
    high: Arc<AtomicU64>,
}

impl Counter {
    pub(crate) fn new(hook: Hook) -> Self {
        Counter {
            hook,
            high: Arc::new(AtomicU64::new(0)),
        }
    }

    /// The read has got to byte `off` of the file.
    #[inline]
    pub(crate) fn reach(&self, off: u64) {
        if off > self.high.load(Relaxed) {
            let prev = self.high.fetch_max(off, Relaxed);
            if off > prev {
                (self.hook)(off - prev);
            }
        }
    }
}

/// A reader of a file's bytes that reports how far it has got, starting
/// from offset `at`.
pub(crate) struct Counted<R> {
    inner: R,
    ctr: Counter,
    at: u64,
}

impl<R> Counted<R> {
    pub(crate) fn new(inner: R, ctr: Counter, at: u64) -> Self {
        Counted { inner, ctr, at }
    }
}

impl<R: Read> Read for Counted<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.at += n as u64;
        self.ctr.reach(self.at);
        Ok(n)
    }
}

/// `r`, counted from offset `at` if there is a counter.
pub(crate) fn counted(
    r: Box<dyn Read + Send>,
    ctr: Option<&Counter>,
    at: u64,
) -> Box<dyn Read + Send> {
    match ctr {
        Some(c) => Box::new(Counted::new(r, c.clone(), at)),
        None => r,
    }
}

type Resolver = Box<dyn Fn(&Path) -> Option<Hook> + Send + Sync>;

struct Default {
    resolve: Resolver,
    /// the counter of each path asked about, shared by all its opens
    seen: Mutex<HashMap<PathBuf, Option<Counter>>>,
}

static DEFAULT: OnceLock<Default> = OnceLock::new();

/// For the `mmft` binary: `f` is asked about each input path opened without
/// a hook of its own (`-` for stdin), once per path, and gives the hook to
/// count it with, or None. Every open of that path then shares one count, so
/// a file opened again (to look at its format first, or for a second pass)
/// is still counted once. Only the first call has an effect.
#[doc(hidden)]
pub fn set_default<F, H>(f: F)
where
    F: Fn(&Path) -> Option<H> + Send + Sync + 'static,
    H: Fn(u64) + Send + Sync + 'static,
{
    let _ = DEFAULT.set(Default {
        resolve: Box::new(move |p| f(p).map(|h| Arc::new(h) as Hook)),
        seen: Mutex::new(HashMap::new()),
    });
}

/// The counter for an input opened without a hook of its own (None: stdin).
pub(crate) fn for_path(path: Option<&Path>) -> Option<Counter> {
    let d = DEFAULT.get()?;
    let p = path.unwrap_or(Path::new("-"));
    let mut seen = d.seen.lock().unwrap();
    if let Some(c) = seen.get(p) {
        return c.clone();
    }
    let c = (d.resolve)(p).map(Counter::new);
    seen.insert(p.to_path_buf(), c.clone());
    c
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::AtomicU64;

    fn sum() -> (Counter, Arc<AtomicU64>, Arc<AtomicU64>) {
        let total = Arc::new(AtomicU64::new(0));
        let calls = Arc::new(AtomicU64::new(0));
        let (t, c) = (Arc::clone(&total), Arc::clone(&calls));
        let ctr = Counter::new(Arc::new(move |n| {
            t.fetch_add(n, Relaxed);
            c.fetch_add(1, Relaxed);
        }));
        (ctr, total, calls)
    }

    #[test]
    fn offsets_count_once_whatever_their_order() {
        let (c, total, calls) = sum();
        for off in [10, 5, 10, 40, 0, 39, 100, 100] {
            c.reach(off);
        }
        assert_eq!(total.load(Relaxed), 100);
        assert_eq!(calls.load(Relaxed), 3);
        // a clone shares the mark; a second read from the start adds nothing
        let mut r = Counted::new(io::Cursor::new(vec![0u8; 150]), c.clone(), 0);
        io::copy(&mut r, &mut io::sink()).unwrap();
        assert_eq!(total.load(Relaxed), 150);
    }

    #[test]
    fn counted_reader_starts_at_its_offset() {
        let (c, total, _) = sum();
        let mut r = counted(Box::new(io::Cursor::new(vec![1u8; 30])), Some(&c), 7);
        let mut v = Vec::new();
        r.read_to_end(&mut v).unwrap();
        assert_eq!((v.len(), total.load(Relaxed)), (30, 37));
    }
}
