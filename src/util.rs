//! Small helpers: the default thread count and natural ordering.

use anyhow::{bail, Context, Result};
use std::cmp::Ordering;

/// Default worker threads: the LSF allocation inside an LSF job
/// (`LSB_DJOB_NUMPROC`), else the available cores, at most 8.
pub fn default_threads() -> usize {
    if let Some(n) = std::env::var("LSB_DJOB_NUMPROC")
        .ok()
        .and_then(|s| s.parse::<usize>().ok())
    {
        return n.max(1);
    }
    std::thread::available_parallelism()
        .map(|n| n.get().min(8))
        .unwrap_or(1)
}

/// None for `-` (stdin or stdout), else `p`: how every path argument in
/// this crate reads `-`.
pub(crate) fn not_dash(p: &std::path::Path) -> Option<&std::path::Path> {
    (p.as_os_str() != "-").then_some(p)
}

/// `-` (stdin or stdout) for None.
pub(crate) fn dash(p: Option<&std::path::Path>) -> &std::path::Path {
    p.unwrap_or(std::path::Path::new("-"))
}

/// `n` threads, or [`default_threads`] for 0, as every `threads` argument
/// in this crate takes it.
pub(crate) fn threads_or_default(n: usize) -> usize {
    if n == 0 {
        default_threads()
    } else {
        n
    }
}

/// xoshiro256** seeded through splitmix64: fast, reproducible, good enough
/// for sampling.
#[doc(hidden)]
pub struct Rng([u64; 4]);

impl Rng {
    pub fn new(seed: u64) -> Self {
        let mut z = seed;
        let mut next = || {
            z = z.wrapping_add(0x9e3779b97f4a7c15);
            let mut x = z;
            x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
            x ^ (x >> 31)
        };
        Rng([next(), next(), next(), next()])
    }

    pub fn next_u64(&mut self) -> u64 {
        let s = &mut self.0;
        let r = s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = s[3].rotate_left(45);
        r
    }

    /// Uniform in [0, n).
    pub fn below(&mut self, n: u64) -> u64 {
        ((self.next_u64() as u128 * n as u128) >> 64) as u64
    }

    /// Uniform in [0, 1).
    pub fn unit(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }
}

/// "Natural" order: digit runs compare as numbers (chr2 < chr10).
///
/// ```
/// let mut names = [&b"chr10"[..], b"chr2", b"chrX", b"chr1"];
/// names.sort_by(|a, b| mmft::util::natural_cmp(a, b));
/// assert_eq!(names, [&b"chr1"[..], b"chr2", b"chr10", b"chrX"]);
/// ```
pub fn natural_cmp(a: &[u8], b: &[u8]) -> Ordering {
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        if a[i].is_ascii_digit() && b[j].is_ascii_digit() {
            let si = i;
            while i < a.len() && a[i].is_ascii_digit() {
                i += 1;
            }
            let sj = j;
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            let x = trim_zeros(&a[si..i]);
            let y = trim_zeros(&b[sj..j]);
            let o = x.len().cmp(&y.len()).then_with(|| x.cmp(y));
            if o != Ordering::Equal {
                return o;
            }
        } else {
            let o = a[i].cmp(&b[j]);
            if o != Ordering::Equal {
                return o;
            }
            i += 1;
            j += 1;
        }
    }
    (a.len() - i).cmp(&(b.len() - j)).then_with(|| a.cmp(b))
}

fn trim_zeros(s: &[u8]) -> &[u8] {
    let k = s.iter().take_while(|&&c| c == b'0').count();
    &s[k.min(s.len().saturating_sub(1))..]
}

/// Parses "1,000" / "1000" / "1k" style positions.
#[doc(hidden)]
pub fn parse_pos(s: &str) -> Result<u64> {
    let t: String = s.chars().filter(|c| *c != ',' && *c != '_').collect();
    let (num, mult) = match t.chars().last().map(|c| c.to_ascii_lowercase()) {
        Some('k') => (&t[..t.len() - 1], 1_000f64),
        Some('m') => (&t[..t.len() - 1], 1_000_000f64),
        Some('g') => (&t[..t.len() - 1], 1_000_000_000f64),
        _ => (&t[..], 1f64),
    };
    if mult == 1.0 {
        return num
            .parse::<u64>()
            .with_context(|| format!("bad position '{s}'"));
    }
    let v: f64 = num.parse().with_context(|| format!("bad position '{s}'"))?;
    Ok((v * mult).round() as u64)
}

/// Parses "START-END" (1-based, inclusive). Either side may be empty.
#[doc(hidden)]
pub fn parse_range(s: &str) -> Result<(Option<u64>, Option<u64>)> {
    let s = s.trim();
    let Some((a, b)) = s.split_once('-') else {
        bail!("bad range '{s}': expected START-END, e.g. 1-1000");
    };
    let a = if a.trim().is_empty() {
        None
    } else {
        Some(parse_pos(a.trim())?)
    };
    let b = if b.trim().is_empty() {
        None
    } else {
        Some(parse_pos(b.trim())?)
    };
    if a == Some(0) {
        bail!("bad range '{s}': positions are 1-based");
    }
    if let (Some(x), Some(y)) = (a, b) {
        if x > y {
            bail!("bad range '{s}': start is after end");
        }
    }
    Ok((a, b))
}

/// Parses a human size: 10Mb, 3k, 5G, 1500 (bases/bytes).
#[doc(hidden)]
pub fn parse_size(s: &str) -> Result<u64> {
    let t = s.trim().to_ascii_lowercase();
    let t = t.strip_suffix('b').unwrap_or(&t);
    parse_pos(t).with_context(|| format!("bad size '{s}' (try 10Mb, 3kb, 5Gb)"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn natural() {
        let mut v: Vec<&[u8]> = vec![b"chr10", b"chr2", b"chr1", b"chrX", b"chr02", b"scaf_1"];
        v.sort_by(|a, b| natural_cmp(a, b));
        assert_eq!(
            v,
            vec![
                &b"chr1"[..],
                b"chr02",
                b"chr2",
                b"chr10",
                b"chrX",
                b"scaf_1"
            ]
        );
    }

    #[test]
    fn ranges() {
        assert_eq!(parse_range("1-100").unwrap(), (Some(1), Some(100)));
        assert_eq!(parse_range("1,000-2k").unwrap(), (Some(1000), Some(2000)));
        assert_eq!(parse_range("5-").unwrap(), (Some(5), None));
        assert!(parse_range("0-5").is_err());
        assert!(parse_range("9-5").is_err());
        assert_eq!(parse_size("10Mb").unwrap(), 10_000_000);
        assert_eq!(parse_size("1.5kb").unwrap(), 1500);
    }

    #[test]
    fn rng_bounds() {
        let mut r = Rng::new(1);
        for _ in 0..1000 {
            assert!(r.below(7) < 7);
            let u = r.unit();
            assert!((0.0..1.0).contains(&u));
        }
    }
}
