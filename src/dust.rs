//! Low-complexity intervals by symmetric DUST, as sdust finds them.
//!
//! Symmetric DUST is Morgulis et al. 2006 (J. Comput. Biol. 13:1028); this
//! is a port of Heng Li's sdust from minimap2's sdust.c (MIT licence;
//! Copyright (c) 2018- Dana-Farber Cancer Institute, 2017-2018 Broad
//! Institute, Inc.), with sdust's defaults: window 64, threshold 20.
//!
//! One change: a base other than A/C/G/T (either case) ends the stretch
//! being scanned, window and all. sdust carries the window's words across
//! such a base, so it can mask up to a window of sequence just after a gap
//! that follows low-complexity sequence; dustmasker doesn't. On A/C/G/T the
//! intervals are sdust's (and dustmasker's).
//!
//! As the window starts afresh at each break, and whether an interval is
//! found depends only on bases from its start on (it is at most W + 2
//! long), a piece of a sequence scanned with `Dust::context` bases on both
//! sides gives the whole sequence's intervals inside the piece.

const WLEN: usize = 3;
const WTOT: usize = 1 << (2 * WLEN);
const WMSK: u32 = WTOT as u32 - 1;

static NT4: [u8; 256] = {
    let mut t = [4u8; 256];
    let mut i = 0;
    while i < 4 {
        t[b"ACGT"[i] as usize] = i as u8;
        t[b"acgt"[i] as usize] = i as u8;
        i += 1;
    }
    t
};

/// A perfect interval: [start, finish), its score and words.
#[derive(Clone, Copy, Debug)]
struct Perf {
    start: usize,
    finish: usize,
    r: i64,
    l: i64,
}

/// sdust state, reusable across sequences (and cheap to make, one per
/// thread).
///
/// ```
/// use mmft::Dust;
///
/// let mut seq = b"ACGTTGCAAGCTAGCTAGGATCGATCGTAGCTAGCT".to_vec();
/// seq.extend_from_slice(&[b'A'; 60]); // a poly-A tail
/// let mut low = Vec::new();
/// Dust::new(64, 20).run(&seq, &mut low);
/// assert_eq!(low, [(36, 96)]); // [start, end), 0-based
/// ```
pub struct Dust {
    /// score threshold
    t: i64,
    /// window, bases
    w: usize,
    /// the window's words: a ring of `mask + 1` slots from `head`
    ring: Vec<u8>,
    mask: usize,
    head: usize,
    n: usize,
    /// perfect intervals in the window, by descending start, then
    /// ascending finish
    perf: Vec<Perf>,
    /// word counts in the window and in its suffix with no word too common
    cw: [i32; WTOT],
    cv: [i32; WTOT],
    rw: i64,
    rv: i64,
    /// words in that suffix
    suf: usize,
}

impl Dust {
    /// `window` bases (at least 3), score `threshold` (sdust -w, -t).
    pub fn new(window: usize, threshold: u32) -> Self {
        assert!(window >= WLEN);
        let slots = window.next_power_of_two();
        Dust {
            t: threshold as i64,
            w: window,
            ring: vec![0; slots],
            mask: slots - 1,
            head: 0,
            n: 0,
            perf: Vec::new(),
            cw: [0; WTOT],
            cv: [0; WTOT],
            rw: 0,
            rv: 0,
            suf: 0,
        }
    }

    /// Bases of context a piece needs on each side.
    pub fn context(&self) -> usize {
        self.w + WLEN
    }

    /// Word `i` of the window.
    #[inline]
    fn word(&self, i: usize) -> usize {
        self.ring[(self.head + i) & self.mask] as usize
    }

    fn reset(&mut self) {
        (self.head, self.n) = (0, 0);
        self.perf.clear();
        self.cw = [0; WTOT];
        self.cv = [0; WTOT];
        (self.rw, self.rv, self.suf) = (0, 0, 0);
    }

    /// Appends the low-complexity intervals of `seq` to `out` as [start,
    /// end), merged where they overlap or touch.
    pub fn run(&mut self, seq: &[u8], out: &mut Vec<(usize, usize)>) {
        self.reset();
        let first = out.len();
        let (mut l, mut word) = (0usize, 0u32);
        for i in 0..=seq.len() {
            let b = seq.get(i).map_or(4, |&c| NT4[c as usize]);
            if b < 4 {
                l += 1;
                word = (word << 2 | b as u32) & WMSK;
                if l >= WLEN {
                    // start of the current window
                    let start = l.saturating_sub(self.w) + (i + 1 - l);
                    self.save(out, first, start);
                    self.shift(word as usize);
                    if self.rw * 10 > self.suf as i64 * self.t {
                        self.find_perfect(start);
                    }
                }
            } else if l > 0 {
                // a break (or the end): flush, and start afresh
                let mut start = (l + 1).saturating_sub(self.w) + (i + 1 - l);
                while !self.perf.is_empty() {
                    self.save(out, first, start);
                    start += 1;
                }
                self.reset();
                (l, word) = (0, 0);
            }
        }
    }

    fn shift(&mut self, t: usize) {
        if self.n > self.w - WLEN {
            let s = self.word(0);
            self.head = (self.head + 1) & self.mask;
            self.n -= 1;
            self.cw[s] -= 1;
            self.rw -= self.cw[s] as i64;
            if self.suf > self.n {
                self.suf -= 1;
                self.cv[s] -= 1;
                self.rv -= self.cv[s] as i64;
            }
        }
        self.ring[(self.head + self.n) & self.mask] = t as u8;
        self.n += 1;
        self.suf += 1;
        self.rw += self.cw[t] as i64;
        self.cw[t] += 1;
        self.rv += self.cv[t] as i64;
        self.cv[t] += 1;
        if self.cv[t] as i64 * 10 > self.t * 2 {
            loop {
                let s = self.word(self.n - self.suf);
                self.cv[s] -= 1;
                self.rv -= self.cv[s] as i64;
                self.suf -= 1;
                if s == t {
                    break;
                }
            }
        }
    }

    /// Saves the perfect interval that left the window starting at
    /// `start`, and drops those that left.
    fn save(&mut self, out: &mut Vec<(usize, usize)>, first: usize, start: usize) {
        let Some(&p) = self.perf.last() else { return };
        if p.start >= start {
            return;
        }
        let mine = out.len() > first;
        match out.last_mut() {
            Some(last) if mine && p.start <= last.1 => last.1 = last.1.max(p.finish),
            _ => out.push((p.start, p.finish)),
        }
        while self.perf.last().is_some_and(|p| p.start < start) {
            self.perf.pop();
        }
    }

    /// sdust's find_perfect. It rescans the perfect intervals from the
    /// first for each candidate; the best score among them only grows as
    /// candidates move left, so here the scan carries on where it stopped
    /// (same intervals, without the quadratic cost).
    fn find_perfect(&mut self, start: usize) {
        let mut c = self.cv;
        let mut r = self.rv;
        let (mut max_r, mut max_l) = (0i64, 0i64);
        let n = self.n;
        let mut j = 0;
        for i in (0..n - self.suf).rev() {
            let t = self.word(i);
            r += c[t] as i64;
            c[t] += 1;
            let (new_r, new_l) = (r, (n - i - 1) as i64);
            if new_r * 10 > self.t * new_l {
                while j < self.perf.len() && self.perf[j].start >= i + start {
                    let p = self.perf[j];
                    if max_r == 0 || p.r * max_l > max_r * p.l {
                        (max_r, max_l) = (p.r, p.l);
                    }
                    j += 1;
                }
                if max_r == 0 || new_r * max_l >= max_r * new_l {
                    (max_r, max_l) = (new_r, new_l);
                    let p = Perf {
                        start: i + start,
                        finish: n + (WLEN - 1) + start,
                        r: new_r,
                        l: new_l,
                    };
                    self.perf.insert(j, p);
                    j += 1;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::util::Rng;

    fn dust(s: &[u8]) -> Vec<(usize, usize)> {
        let mut v = Vec::new();
        Dust::new(64, 20).run(s, &mut v);
        v
    }

    #[test]
    fn known_intervals() {
        // checked against sdust and dustmasker
        let a = b"ACGTTGCAAGCTAGCTAGGATCGATCGTAGCTAGCTAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAACGATCGTAGCTAGCTAGCATCGATCGTAGCTAGCTAGCTAG";
        assert_eq!(dust(a), [(36, 96)]);
        let mut b = vec![b'A'; 68];
        b.extend_from_slice(b"NNNNNACGTTGCAAGCTAGCTAGGATCGATCGTAGCTAGCTAGCATCGAGGCTTACG");
        // sdust also gives (73, 137): its window runs on across the Ns
        assert_eq!(dust(&b), [(0, 68)]);
        assert!(dust(b"ACGTTGCAAGCTAGCTAGGATCGATCGTAGCTAGCTAGCATCGAGGCTTACG").is_empty());
        assert!(dust(b"").is_empty() && dust(b"NNNN").is_empty());
        assert_eq!(dust(&[b'c'; 100]), [(0, 100)]);
    }

    /// Pieces scanned with context give the whole sequence's intervals.
    #[test]
    fn pieces_match_whole() {
        let mut rng = Rng::new(7);
        let mut d = Dust::new(64, 20);
        for _ in 0..40 {
            // random sequence with low-complexity stretches and N runs
            let mut s = Vec::new();
            while s.len() < 3000 {
                let n = 1 + rng.below(80) as usize;
                match rng.below(4) {
                    0 => s.extend((0..n).map(|_| b"ACGT"[rng.below(4) as usize])),
                    1 => {
                        let unit: Vec<u8> = (0..1 + rng.below(4))
                            .map(|_| b"ACGTacgt"[rng.below(8) as usize])
                            .collect();
                        s.extend(unit.iter().cycle().take(n));
                    }
                    2 => s.extend(std::iter::repeat_n(b'N', rng.below(3) as usize)),
                    _ => s.extend((0..n).map(|_| b"AACGT"[rng.below(5) as usize])),
                }
            }
            let mut whole = Vec::new();
            d.run(&s, &mut whole);
            for step in [97, 500, 1024] {
                let mut got: Vec<(usize, usize)> = Vec::new();
                let c = d.context();
                for a in (0..s.len()).step_by(step) {
                    let b = (a + step).min(s.len());
                    let (x, y) = (a.saturating_sub(c), (b + c).min(s.len()));
                    let mut v = Vec::new();
                    d.run(&s[x..y], &mut v);
                    for (p, q) in v {
                        let (p, q) = ((p + x).max(a), (q + x).min(b));
                        if p >= q {
                            continue;
                        }
                        match got.last_mut() {
                            Some(l) if l.1 >= p => l.1 = l.1.max(q),
                            _ => got.push((p, q)),
                        }
                    }
                }
                assert_eq!(got, whole, "step {step}");
            }
        }
    }
}
