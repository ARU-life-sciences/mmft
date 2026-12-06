//! FASTQ base qualities (Phred+33): Q20/Q30 counts, mean quality, and
//! quality trimming.
//!
//! The mean quality of some bases is the Phred score of their mean error
//! probability, `-10 log10(mean(10^(-q/10)))`, as seqkit, NanoPlot and
//! Dorado compute it, not the mean of their scores: a read of 40s with a
//! few 2s is far worse than its mean score of about 38 says.
//!
//! ```
//! use mmft::qual::Qual;
//! // two bases at Q40 and two at Q10 ('I' and '+')
//! let q = Qual::of(b"II++");
//! assert_eq!((q.bases, q.q20, q.q30), (4, 2, 2));
//! assert!((q.mean().unwrap() - 13.0).abs() < 0.01); // not 25
//! ```

use std::sync::OnceLock;

/// The quality summary of some bases: counts and the sum of their error
/// probabilities. Summaries add up, so a file's is the sum of its reads'.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Qual {
    /// bases
    pub bases: u64,
    /// bases with quality at least 20
    pub q20: u64,
    /// bases with quality at least 30
    pub q30: u64,
    /// the sum of the bases' error probabilities
    pub err: f64,
}

/// Error probability of each quality byte: `10^(-(b-33)/10)`; bytes below
/// `!` count as quality 0.
fn errors() -> &'static [f64; 256] {
    static T: OnceLock<[f64; 256]> = OnceLock::new();
    T.get_or_init(|| {
        let mut t = [1.0; 256];
        for (b, e) in t.iter_mut().enumerate().skip(33) {
            *e = 10f64.powf(-((b - 33) as f64) / 10.0);
        }
        t
    })
}

/// The sum of the error probabilities of quality bytes `q`.
pub fn error_sum(q: &[u8]) -> f64 {
    let t = errors();
    // four sums, so the additions don't wait on each other
    let mut s = [0f64; 4];
    let mut c = q.chunks_exact(4);
    for x in &mut c {
        s[0] += t[x[0] as usize];
        s[1] += t[x[1] as usize];
        s[2] += t[x[2] as usize];
        s[3] += t[x[3] as usize];
    }
    for &b in c.remainder() {
        s[0] += t[b as usize];
    }
    (s[0] + s[1]) + (s[2] + s[3])
}

/// The Phred score of a mean error probability (`err` over `bases` bases).
pub fn phred(err: f64, bases: u64) -> Option<f64> {
    (bases > 0).then(|| -10.0 * (err / bases as f64).log10())
}

/// The mean quality of quality bytes `q` (see the module docs); None for
/// no bases. `mmft seq -Q` keeps the reads whose mean this is at least
/// its threshold, and `mmft stats` reports it per file as `mean_qual`.
///
/// ```
/// assert_eq!(mmft::qual::mean(b"IIII").map(|m| m.round()), Some(40.0));
/// assert_eq!(mmft::qual::mean(b""), None);
/// ```
pub fn mean(q: &[u8]) -> Option<f64> {
    phred(error_sum(q), q.len() as u64)
}

/// For each quality byte, 1 if it is at least Q20 plus 1 << 32 if at least
/// Q30: one lookup counts both.
fn q20_q30() -> &'static [u64; 256] {
    static T: OnceLock<[u64; 256]> = OnceLock::new();
    T.get_or_init(|| {
        let mut t = [0u64; 256];
        for (b, f) in t.iter_mut().enumerate() {
            *f = u64::from(b >= 33 + 20) | u64::from(b >= 33 + 30) << 32;
        }
        t
    })
}

impl Qual {
    /// The summary of quality bytes `q`, in one pass (three passes were
    /// three times slower on short reads); the error sum is added up
    /// exactly as [`error_sum`] does it.
    pub fn of(q: &[u8]) -> Qual {
        let (t, f) = (errors(), q20_q30());
        let (mut s, mut n) = ([0f64; 4], [0u64; 4]);
        let mut c = q.chunks_exact(4);
        for x in &mut c {
            for k in 0..4 {
                s[k] += t[x[k] as usize];
                n[k] += f[x[k] as usize];
            }
        }
        for &b in c.remainder() {
            s[0] += t[b as usize];
            n[0] += f[b as usize];
        }
        Qual {
            bases: q.len() as u64,
            q20: n.iter().map(|&v| v & 0xffff_ffff).sum(),
            q30: n.iter().map(|&v| v >> 32).sum(),
            err: (s[0] + s[1]) + (s[2] + s[3]),
        }
    }

    /// Adds summary `o`.
    pub fn add(&mut self, o: &Qual) {
        self.bases += o.bases;
        self.q20 += o.q20;
        self.q30 += o.q30;
        self.err += o.err;
    }

    /// The mean quality of the bases; None for none.
    pub fn mean(&self) -> Option<f64> {
        phred(self.err, self.bases)
    }
}

/// The part of a read to keep after quality trimming, as `start..end` of
/// its quality bytes `q`: low-quality bases are trimmed from the 5' end
/// against `front` and from the 3' end against `back` (0 trims nothing),
/// with BWA's algorithm as cutadapt `-q FRONT,BACK` runs it. From an end
/// inwards, it sums `cutoff - quality` and cuts where that sum is largest,
/// stopping once it goes negative, so a good base or two among bad ones
/// doesn't stop the trimming. An empty range means nothing is left.
///
/// ```
/// // Q40 x4 then Q2, Q15, Q2 ('#', '0', '#'): cut the last three at 20
/// assert_eq!(mmft::qual::trim(b"IIII#0#", 0, 20), 0..4);
/// assert_eq!(mmft::qual::trim(b"#IIII", 20, 0), 1..5);
/// assert_eq!(mmft::qual::trim(b"####", 0, 20), 0..0);
/// ```
pub fn trim(q: &[u8], front: u8, back: u8) -> std::ops::Range<usize> {
    let score = |b: u8| b as i64 - 33;
    let (mut start, mut stop) = (0, q.len());
    if front > 0 {
        let (mut s, mut best) = (0i64, 0i64);
        for (i, &b) in q.iter().enumerate() {
            s += front as i64 - score(b);
            if s < 0 {
                break;
            }
            if s > best {
                (best, start) = (s, i + 1);
            }
        }
    }
    if back > 0 {
        let (mut s, mut best) = (0i64, 0i64);
        for (i, &b) in q.iter().enumerate().rev() {
            s += back as i64 - score(b);
            if s < 0 {
                break;
            }
            if s > best {
                (best, stop) = (s, i);
            }
        }
    }
    if start >= stop {
        0..0
    } else {
        start..stop
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn summaries_add_up() {
        let (a, b) = (b"II#5?", b"+++!~");
        let mut s = Qual::of(a);
        s.add(&Qual::of(b));
        let mut ab = a.to_vec();
        ab.extend_from_slice(b);
        let w = Qual::of(&ab);
        assert_eq!((s.bases, s.q20, s.q30), (w.bases, w.q20, w.q30));
        assert!((s.err - w.err).abs() < 1e-12);
        // '5' is 20, '?' is 30, '~' is 93
        assert_eq!((w.q20, w.q30), (5, 4));
    }

    #[test]
    fn one_pass_matches_three() {
        // every byte value, in reads of every length up to 70
        let q: Vec<u8> = (0..20_000u32)
            .map(|i| (i.wrapping_mul(2_654_435_761) >> 24) as u8)
            .collect();
        let mut at = 0;
        for len in (0..71).cycle() {
            if at + len > q.len() {
                break;
            }
            let r = &q[at..at + len];
            at += len;
            let s = Qual::of(r);
            assert_eq!(s.bases, r.len() as u64);
            assert_eq!(s.q20, r.iter().filter(|&&b| b >= 53).count() as u64);
            assert_eq!(s.q30, r.iter().filter(|&&b| b >= 63).count() as u64);
            assert_eq!(s.err.to_bits(), error_sum(r).to_bits());
        }
    }

    #[test]
    fn mean_is_of_error_probabilities() {
        // seqkit: '?????+++++' (5 x Q30, 5 x Q10) has AvgQual 12.97
        assert_eq!(format!("{:.2}", mean(b"?????+++++").unwrap()), "12.97");
        assert_eq!(format!("{:.2}", mean(b"I#").unwrap()), "5.01");
        assert_eq!(mean(b"!!!!"), Some(0.0));
    }

    #[test]
    fn trims_as_cutadapt() {
        // cutadapt's own example (docs, "Quality trimming algorithm"):
        // 42 40 26 27 8 7 11 4 2 3 at cutoff 10 keeps the first four
        let q: Vec<u8> = [42, 40, 26, 27, 8, 7, 11, 4, 2, 3]
            .iter()
            .map(|&x| x + 33)
            .collect();
        assert_eq!(trim(&q, 0, 10), 0..4);
        assert_eq!(trim(&q, 0, 0), 0..10);
        // both ends, and nothing left
        assert_eq!(trim(b"##IIII##", 10, 10), 2..6);
        assert_eq!(trim(b"#", 10, 10), 0..0);
        assert_eq!(trim(b"", 10, 10), 0..0);
    }
}
