//! An ordered parallel pipeline: a producer thread makes items, a pool of
//! workers transforms them, and the calling thread consumes the results in
//! the original order.

use anyhow::Result;
use std::collections::BTreeMap;
use std::sync::mpsc::sync_channel;
use std::sync::Mutex;

/// Runs `work` over the items from `produce` on `threads` workers (each with
/// its own state from `init`) and passes the results to `consume` in order.
/// At most a few items per thread are in flight, so memory stays bounded.
/// With one thread everything runs inline. A `consume` error stops the
/// pipeline; a `produce` error is returned after the items before it.
pub fn ordered<I, O, S, P, N, W, C>(
    threads: usize,
    mut produce: P,
    init: N,
    work: W,
    mut consume: C,
) -> Result<()>
where
    I: Send,
    O: Send,
    P: FnMut() -> Result<Option<I>> + Send,
    N: Fn() -> S + Sync,
    W: Fn(&mut S, I) -> O + Sync,
    C: FnMut(O) -> Result<()>,
{
    if threads <= 1 {
        let mut st = init();
        while let Some(i) = produce()? {
            consume(work(&mut st, i))?;
        }
        return Ok(());
    }
    let window = threads * 3;
    let prod_err: Mutex<Option<anyhow::Error>> = Mutex::new(None);
    // `window` tokens bound the items in flight; the channels hold that
    // many, so no send ever blocks and no thread can deadlock on exit
    let (tok_tx, tok_rx) = sync_channel::<()>(window);
    for _ in 0..window {
        tok_tx.send(()).unwrap();
    }
    let (job_tx, job_rx) = sync_channel::<(u64, I)>(window);
    let (res_tx, res_rx) = sync_channel::<(u64, O)>(window);
    let job_rx = Mutex::new(job_rx);
    std::thread::scope(|sc| {
        let prod_err = &prod_err;
        sc.spawn(move || {
            let mut seq = 0u64;
            while tok_rx.recv().is_ok() {
                match produce() {
                    Ok(Some(i)) => {
                        if job_tx.send((seq, i)).is_err() {
                            return;
                        }
                        seq += 1;
                    }
                    Ok(None) => return,
                    Err(e) => {
                        *prod_err.lock().unwrap() = Some(e);
                        return;
                    }
                }
            }
        });
        let (job_rx, init, work) = (&job_rx, &init, &work);
        for _ in 0..threads {
            let res_tx = res_tx.clone();
            sc.spawn(move || {
                let mut st = init();
                loop {
                    let job = job_rx.lock().unwrap().recv();
                    let Ok((s, i)) = job else { return };
                    if res_tx.send((s, work(&mut st, i))).is_err() {
                        return;
                    }
                }
            });
        }
        drop(res_tx);
        let mut pending = BTreeMap::new();
        let mut next = 0u64;
        let r = (|| -> Result<()> {
            for (s, o) in res_rx.iter() {
                pending.insert(s, o);
                while let Some(o) = pending.remove(&next) {
                    next += 1;
                    consume(o)?;
                    let _ = tok_tx.send(());
                }
            }
            Ok(())
        })();
        // on error, these drops let the producer and workers finish
        drop(tok_tx);
        drop(res_rx);
        r
    })?;
    if let Some(e) = prod_err.into_inner().unwrap() {
        return Err(e);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keeps_order_and_reports_errors() {
        for threads in [1, 2, 7] {
            let mut i = 0u64;
            let mut got = vec![];
            ordered(
                threads,
                || {
                    i += 1;
                    Ok((i <= 1000).then_some(i))
                },
                || (),
                |_, x| {
                    if x % 97 == 0 {
                        std::thread::sleep(std::time::Duration::from_millis(1));
                    }
                    x * 2
                },
                |x| {
                    got.push(x);
                    Ok(())
                },
            )
            .unwrap();
            assert_eq!(got, (1..=1000).map(|x| x * 2).collect::<Vec<_>>());
            // a consumer error stops everything
            let mut i = 0u64;
            let r = ordered(
                threads,
                || {
                    i += 1;
                    Ok(Some(i))
                },
                || (),
                |_, x| x,
                |x| {
                    if x == 50 {
                        anyhow::bail!("stop")
                    } else {
                        Ok(())
                    }
                },
            );
            assert!(r.is_err());
            // a producer error arrives after the items before it
            let mut i = 0u64;
            let mut n = 0;
            let r = ordered(
                threads,
                || {
                    i += 1;
                    if i == 20 {
                        anyhow::bail!("bad input")
                    }
                    Ok(Some(i))
                },
                || (),
                |_, x| x,
                |_| {
                    n += 1;
                    Ok(())
                },
            );
            assert!(r.is_err() && n == 19);
        }
    }
}
