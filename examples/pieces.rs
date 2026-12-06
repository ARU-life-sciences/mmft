//! Checks `mmft::fasta_pieces` against `Reader::next` on a real file and
//! times both. Per record, each works out the length, the G+C count and a
//! hash of the raw bytes (polynomial mod 2^61 - 1, which pieces can join),
//! and the two lists must be equal. With `PIECES_WORK=len`, each counts
//! only the bases (the hash is per byte and slow; this shows what the
//! pieces themselves cost).
//!
//! ```text
//! cargo run --release --example pieces -- FILE [THREADS...]
//! ```

use std::time::Instant;

const P: u64 = (1 << 61) - 1;
const B: u64 = 1_000_003;

static LIGHT: std::sync::LazyLock<bool> =
    std::sync::LazyLock::new(|| std::env::var("PIECES_WORK").is_ok_and(|w| w == "len"));

fn mulmod(a: u64, b: u64) -> u64 {
    let x = a as u128 * b as u128;
    let r = (x as u64 & P) + (x >> 61) as u64;
    if r >= P {
        r - P
    } else {
        r
    }
}

/// Length, G+C and (hash, B^bytes) of some raw bytes.
#[derive(Clone, Copy, Default, PartialEq, Eq, Debug)]
struct Sum {
    len: u64,
    gc: u64,
    hash: u64,
    pow: u64,
}

impl Sum {
    fn of(raw: &[u8]) -> Sum {
        if *LIGHT {
            let len = (raw.len() - mmft::seq::count_non_bases(raw)) as u64;
            return Sum {
                len,
                ..Sum::default()
            };
        }
        let (mut hash, mut pow, mut gc) = (0, 1, 0);
        for &b in raw {
            hash = (mulmod(hash, B) + b as u64) % P;
            pow = mulmod(pow, B);
            gc += matches!(b, b'G' | b'C' | b'g' | b'c') as u64;
        }
        let len = (raw.len() - mmft::seq::count_non_bases(raw)) as u64;
        Sum { len, gc, hash, pow }
    }

    /// This, then `o`.
    fn join(&mut self, o: &Sum) {
        if *LIGHT {
            self.len += o.len;
            return;
        }
        self.hash = (mulmod(self.hash, o.pow) + o.hash) % P;
        self.pow = mulmod(self.pow, o.pow);
        self.len += o.len;
        self.gc += o.gc;
    }
}

type Rows = Vec<(Vec<u8>, Sum)>;

fn serial(path: &str, threads: usize) -> anyhow::Result<Rows> {
    let mut r = mmft::open_with_threads(path, threads)?;
    let mut rows = Vec::new();
    while let Some(rec) = r.next()? {
        rows.push((rec.head.to_vec(), Sum::of(rec.raw)));
    }
    Ok(rows)
}

fn pieces(path: &str, threads: usize) -> anyhow::Result<(Rows, usize)> {
    let mut r = mmft::open_with_threads(path, threads)?;
    let mut rows: Rows = Vec::new();
    let mut outputs = 0;
    mmft::fasta_pieces(
        &mut r,
        threads,
        || (),
        Vec::new,
        |_, o: &mut Vec<(Option<Vec<u8>>, Sum)>, p| {
            o.push((p.head.map(<[u8]>::to_vec), Sum::of(p.raw)))
        },
        |o| {
            outputs += 1;
            for (h, s) in o {
                match h {
                    Some(h) => rows.push((h, s)),
                    None => rows.last_mut().unwrap().1.join(&s),
                }
            }
            Ok(true)
        },
    )?;
    Ok((rows, outputs))
}

fn main() -> anyhow::Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some(path) = args.first() else {
        anyhow::bail!("usage: pieces FILE [THREADS...]");
    };
    let threads: Vec<usize> = match args.len() {
        1 => vec![1, 4],
        _ => args[1..]
            .iter()
            .map(|t| t.parse())
            .collect::<Result<_, _>>()?,
    };
    let t = Instant::now();
    let want = serial(path, 4)?;
    let s = t.elapsed().as_secs_f64();
    let bases: u64 = want.iter().map(|r| r.1.len).sum();
    println!("file\tmethod\tthreads\tseconds\trecords\tbases\toutputs\tsame");
    println!(
        "{path}\tReader::next\t4\t{s:.2}\t{}\t{bases}\t-\t-",
        want.len()
    );
    for &n in &threads {
        let t = Instant::now();
        let (got, outputs) = pieces(path, n)?;
        let s = t.elapsed().as_secs_f64();
        let same = got == want;
        println!(
            "{path}\tfasta_pieces\t{n}\t{s:.2}\t{}\t{}\t{outputs}\t{same}",
            got.len(),
            got.iter().map(|r| r.1.len).sum::<u64>()
        );
        if !same {
            let i = got.iter().zip(&want).position(|(a, b)| a != b);
            anyhow::bail!("differs from Reader::next (first at record {i:?})");
        }
    }
    Ok(())
}
