//! Throwaway (not committed): peak memory of reading a file through
//! `mmft::open_with_threads`, as mdax does. Prints records, GC bases,
//! seconds, peak RssAnon MB, peak RssFile MB, VmHWM MB.
//!
//! readmem FILE THREADS [WORKERS]
//! With WORKERS > 0 the reads are copied into batches of 1000 and handed to
//! that many worker threads, which allocate and free per read (mdax's shape).
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering::Relaxed};
use std::sync::{mpsc, Arc, Mutex};
use std::time::{Duration, Instant};

fn kb(field: &str) -> u64 {
    let s = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    s.lines()
        .find(|l| l.starts_with(field))
        .and_then(|l| l.split_whitespace().nth(1)?.parse().ok())
        .unwrap_or(0)
}

fn gc(v: &[u8]) -> u64 {
    v.iter().filter(|&&b| b == b'G' || b == b'C').count() as u64
}

fn main() -> anyhow::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (path, threads) = (&a[1], a[2].parse::<usize>()?);
    let workers = a.get(3).map(|s| s.parse::<usize>()).transpose()?.unwrap_or(0);
    let stop = Arc::new(AtomicBool::new(false));
    let (ma, mf) = (Arc::new(AtomicU64::new(0)), Arc::new(AtomicU64::new(0)));
    let sampler = {
        let (stop, ma, mf) = (stop.clone(), ma.clone(), mf.clone());
        std::thread::spawn(move || {
            while !stop.load(Relaxed) {
                ma.fetch_max(kb("RssAnon:"), Relaxed);
                mf.fetch_max(kb("RssFile:"), Relaxed);
                std::thread::sleep(Duration::from_millis(20));
            }
        })
    };
    let t0 = Instant::now();
    let mut r = mmft::open_with_threads(path, threads)?;
    let mut n = 0u64;
    let total = Arc::new(AtomicU64::new(0));
    if workers == 0 {
        while let Some(rec) = r.next()? {
            n += 1;
            total.fetch_add(gc(&rec.bases()), Relaxed);
        }
    } else {
        let (tx, rx) = mpsc::sync_channel::<Vec<Vec<u8>>>(workers * 2);
        let rx = Arc::new(Mutex::new(rx));
        let hs: Vec<_> = (0..workers)
            .map(|_| {
                let (rx, total) = (rx.clone(), total.clone());
                std::thread::spawn(move || loop {
                    let b = { rx.lock().unwrap().recv() };
                    let Ok(b) = b else { break };
                    let mut s = 0;
                    for v in &b {
                        // a per-read allocation in the worker, as mdax's
                        // per-read work makes
                        let mut rc = v.clone();
                        rc.reverse();
                        s += gc(&rc);
                    }
                    total.fetch_add(s, Relaxed);
                })
            })
            .collect();
        let mut batch = Vec::with_capacity(1000);
        while let Some(rec) = r.next()? {
            n += 1;
            batch.push(rec.bases().into_owned());
            if batch.len() == 1000 {
                tx.send(std::mem::replace(&mut batch, Vec::with_capacity(1000)))?;
            }
        }
        if !batch.is_empty() {
            tx.send(batch)?;
        }
        drop(tx);
        for h in hs {
            h.join().unwrap();
        }
    }
    let secs = t0.elapsed().as_secs_f64();
    stop.store(true, Relaxed);
    sampler.join().unwrap();
    println!(
        "{n}\t{}\t{secs:.2}\t{}\t{}\t{}",
        total.load(Relaxed),
        ma.load(Relaxed) / 1024,
        mf.load(Relaxed) / 1024,
        kb("VmHWM:") / 1024
    );
    Ok(())
}
