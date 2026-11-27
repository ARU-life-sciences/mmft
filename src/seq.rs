//! Byte-level sequence kernels: counting, newline stripping, complement.
//!
//! The counting loops are written so LLVM vectorises them (byte-wide lane
//! accumulators, flushed every 255 iterations) and are compiled twice, once
//! with AVX2, picked at runtime.

use memchr::memchr;

/// Compiles `$body` as a baseline function plus an AVX2 copy chosen at
/// runtime on x86_64.
macro_rules! multiversion {
    ($(#[$m:meta])* pub fn $name:ident($($arg:ident: $ty:ty),*) $(-> $ret:ty)? $body:block) => {
        $(#[$m])*
        #[inline]
        pub fn $name($($arg: $ty),*) $(-> $ret)? {
            #[inline(always)]
            fn inner($($arg: $ty),*) $(-> $ret)? $body
            #[cfg(target_arch = "x86_64")]
            {
                #[target_feature(enable = "avx2")]
                unsafe fn avx2($($arg: $ty),*) $(-> $ret)? { inner($($arg),*) }
                if std::is_x86_feature_detected!("avx2") {
                    return unsafe { avx2($($arg),*) };
                }
            }
            inner($($arg),*)
        }
    };
}

const LANES: usize = 32;

multiversion! {
    /// Number of bytes equal to `c`.
    pub fn count_byte(s: &[u8], c: u8) -> usize {
        let mut total = 0usize;
        for block in s.chunks(255 * LANES) {
            let mut acc = [0u8; LANES];
            let mut it = block.chunks_exact(LANES);
            for x in &mut it {
                for i in 0..LANES {
                    acc[i] += (x[i] == c) as u8;
                }
            }
            total += acc.iter().map(|&v| v as usize).sum::<usize>();
            total += it.remainder().iter().filter(|&&b| b == c).count();
        }
        total
    }
}

multiversion! {
    /// Number of `\n` plus `\r` bytes.
    pub fn count_newlines(s: &[u8]) -> usize {
        let mut total = 0usize;
        for block in s.chunks(255 * LANES) {
            let mut acc = [0u8; LANES];
            let mut it = block.chunks_exact(LANES);
            for x in &mut it {
                for i in 0..LANES {
                    acc[i] += ((x[i] == b'\n') | (x[i] == b'\r')) as u8;
                }
            }
            total += acc.iter().map(|&v| v as usize).sum::<usize>();
            total += it
                .remainder()
                .iter()
                .filter(|&&b| b == b'\n' || b == b'\r')
                .count();
        }
        total
    }
}

/// Base composition counts. `t` includes `U`; `lower` counts soft-masked
/// (lowercase) letters; `nl` counts line-break bytes.
#[derive(Default, Clone, Copy, Debug, PartialEq, Eq)]
pub struct Comp {
    pub a: u64,
    pub c: u64,
    pub g: u64,
    pub t: u64,
    pub n: u64,
    pub lower: u64,
    pub nl: u64,
}

impl Comp {
    /// Bases counted (bytes that are not line breaks), given the byte total.
    pub fn gc(&self) -> u64 {
        self.g + self.c
    }

    pub fn acgt(&self) -> u64 {
        self.a + self.c + self.g + self.t
    }

    pub fn add(&mut self, o: &Comp) {
        self.a += o.a;
        self.c += o.c;
        self.g += o.g;
        self.t += o.t;
        self.n += o.n;
        self.lower += o.lower;
        self.nl += o.nl;
    }
}

multiversion! {
    /// Adds the composition of `s` (raw bytes, line breaks allowed) to `out`.
    pub fn composition(s: &[u8], out: &mut Comp) {
        for block in s.chunks(255 * LANES) {
            let mut a = [0u8; LANES];
            let mut c = [0u8; LANES];
            let mut g = [0u8; LANES];
            let mut t = [0u8; LANES];
            let mut n = [0u8; LANES];
            let mut lo = [0u8; LANES];
            let mut nl = [0u8; LANES];
            let mut it = block.chunks_exact(LANES);
            for x in &mut it {
                for i in 0..LANES {
                    let b = x[i];
                    let l = b | 0x20;
                    a[i] += (l == b'a') as u8;
                    c[i] += (l == b'c') as u8;
                    g[i] += (l == b'g') as u8;
                    t[i] += ((l == b't') | (l == b'u')) as u8;
                    n[i] += (l == b'n') as u8;
                    lo[i] += (b.wrapping_sub(b'a') < 26) as u8;
                    nl[i] += ((b == b'\n') | (b == b'\r')) as u8;
                }
            }
            let s = |v: &[u8; LANES]| v.iter().map(|&x| x as u64).sum::<u64>();
            out.a += s(&a);
            out.c += s(&c);
            out.g += s(&g);
            out.t += s(&t);
            out.n += s(&n);
            out.lower += s(&lo);
            out.nl += s(&nl);
            for &b in it.remainder() {
                let l = b | 0x20;
                out.a += (l == b'a') as u64;
                out.c += (l == b'c') as u64;
                out.g += (l == b'g') as u64;
                out.t += ((l == b't') | (l == b'u')) as u64;
                out.n += (l == b'n') as u64;
                out.lower += (b.wrapping_sub(b'a') < 26) as u64;
                out.nl += ((b == b'\n') | (b == b'\r')) as u64;
            }
        }
    }
}

/// Position of the first `>` in `s` (None if absent) and the number of line
/// breaks (`\n`, `\r`) before it, in one pass.
#[inline]
pub fn find_gt_count_nl(s: &[u8]) -> (Option<usize>, usize) {
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx2") {
            // Safety: AVX2 support was just checked.
            return unsafe { find_gt_count_nl_avx2(s) };
        }
    }
    find_gt_count_nl_scalar(s)
}

fn find_gt_count_nl_scalar(s: &[u8]) -> (Option<usize>, usize) {
    match memchr(b'>', s) {
        Some(i) => (Some(i), count_newlines(&s[..i])),
        None => (None, count_newlines(s)),
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn find_gt_count_nl_avx2(s: &[u8]) -> (Option<usize>, usize) {
    use std::arch::x86_64::*;
    let gt = _mm256_set1_epi8(b'>' as i8);
    let nl = _mm256_set1_epi8(b'\n' as i8);
    let cr = _mm256_set1_epi8(b'\r' as i8);
    let p = s.as_ptr();
    let mut i = 0usize;
    let mut n = 0usize;
    while i + 64 <= s.len() {
        let a = _mm256_loadu_si256(p.add(i) as *const __m256i);
        let b = _mm256_loadu_si256(p.add(i + 32) as *const __m256i);
        let ga = _mm256_movemask_epi8(_mm256_cmpeq_epi8(a, gt)) as u32 as u64;
        let gb = _mm256_movemask_epi8(_mm256_cmpeq_epi8(b, gt)) as u32 as u64;
        let la = _mm256_movemask_epi8(_mm256_or_si256(
            _mm256_cmpeq_epi8(a, nl),
            _mm256_cmpeq_epi8(a, cr),
        )) as u32 as u64;
        let lb = _mm256_movemask_epi8(_mm256_or_si256(
            _mm256_cmpeq_epi8(b, nl),
            _mm256_cmpeq_epi8(b, cr),
        )) as u32 as u64;
        let g = ga | (gb << 32);
        let l = la | (lb << 32);
        if g != 0 {
            let k = g.trailing_zeros() as usize;
            n += (l & ((1u64 << k) - 1)).count_ones() as usize;
            return (Some(i + k), n);
        }
        n += l.count_ones() as usize;
        i += 64;
    }
    let (hit, m) = find_gt_count_nl_scalar(&s[i..]);
    (hit.map(|h| h + i), n + m)
}

/// Appends `src` to `out` with `\n` and `\r` removed.
#[inline]
pub fn strip_newlines(src: &[u8], out: &mut Vec<u8>) {
    out.reserve(src.len());
    let mut s = src;
    while let Some(i) = memchr(b'\n', s) {
        let piece = &s[..i];
        out.extend_from_slice(piece.strip_suffix(b"\r").unwrap_or(piece));
        s = &s[i + 1..];
    }
    out.extend_from_slice(s.strip_suffix(b"\r").unwrap_or(s));
}

/// Calls `f` with each run of `src` between line breaks (skipping empties).
#[inline]
pub fn for_each_piece<F: FnMut(&[u8])>(src: &[u8], mut f: F) {
    let mut s = src;
    while let Some(i) = memchr(b'\n', s) {
        let piece = &s[..i];
        let piece = piece.strip_suffix(b"\r").unwrap_or(piece);
        if !piece.is_empty() {
            f(piece);
        }
        s = &s[i + 1..];
    }
    let s = s.strip_suffix(b"\r").unwrap_or(s);
    if !s.is_empty() {
        f(s);
    }
}

const fn make_complement() -> [u8; 256] {
    let mut t = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = i as u8;
        i += 1;
    }
    let pairs: [(u8, u8); 11] = [
        (b'A', b'T'),
        (b'C', b'G'),
        (b'R', b'Y'),
        (b'K', b'M'),
        (b'B', b'V'),
        (b'D', b'H'),
        (b'S', b'S'),
        (b'W', b'W'),
        (b'N', b'N'),
        (b'U', b'A'),
        (b'X', b'X'),
    ];
    let mut k = 0;
    while k < pairs.len() {
        let (x, y) = pairs[k];
        t[x as usize] = y;
        t[(x + 32) as usize] = y + 32;
        if x != b'U' {
            t[y as usize] = x;
            t[(y + 32) as usize] = x + 32;
        }
        k += 1;
    }
    t
}

/// IUPAC-aware complement (case preserved; U -> A; other bytes unchanged).
pub static COMPLEMENT: [u8; 256] = make_complement();

/// Reverse-complements `s` in place.
#[inline]
pub fn revcomp(s: &mut [u8]) {
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx2") {
            // Safety: AVX2 support was just checked.
            unsafe { revcomp_avx2(s) };
            return;
        }
    }
    revcomp_scalar(s);
}

fn revcomp_scalar(s: &mut [u8]) {
    s.reverse();
    for b in s.iter_mut() {
        *b = COMPLEMENT[*b as usize];
    }
}

/// COMPLEMENT restricted to letters, as two 16-entry nibble tables (one for
/// letter codes 0x40..0x4f, one for 0x50..0x5f), each repeated per lane.
const fn nibble_table(base: usize) -> [u8; 32] {
    let c = make_complement();
    let mut t = [0u8; 32];
    let mut i = 0;
    while i < 32 {
        t[i] = c[base + (i % 16)];
        i += 1;
    }
    t
}
static COMP_LO: [u8; 32] = nibble_table(0x40);
static COMP_HI: [u8; 32] = nibble_table(0x50);

/// Reverse-complement with AVX2: 32 bytes at a time from both ends, letters
/// complemented by nibble-table shuffles (case kept), other bytes unchanged.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn revcomp_avx2(s: &mut [u8]) {
    use std::arch::x86_64::*;
    let lo_t = _mm256_loadu_si256(COMP_LO.as_ptr() as *const __m256i);
    let hi_t = _mm256_loadu_si256(COMP_HI.as_ptr() as *const __m256i);
    let rev = _mm256_setr_epi8(
        15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6,
        5, 4, 3, 2, 1, 0,
    );
    let m0f = _mm256_set1_epi8(0x0f);
    let m10 = _mm256_set1_epi8(0x10);
    let m20 = _mm256_set1_epi8(0x20);
    let a = _mm256_set1_epi8(b'a' as i8);
    let z = _mm256_set1_epi8(25);
    let comp_rev = |v: __m256i| -> __m256i {
        let r = _mm256_shuffle_epi8(v, rev);
        let v = _mm256_permute2x128_si256(r, r, 0x01);
        let idx = _mm256_and_si256(v, m0f);
        let lo = _mm256_shuffle_epi8(lo_t, idx);
        let hi = _mm256_shuffle_epi8(hi_t, idx);
        let use_hi = _mm256_cmpeq_epi8(_mm256_and_si256(v, m10), m10);
        let t = _mm256_or_si256(_mm256_blendv_epi8(lo, hi, use_hi), _mm256_and_si256(v, m20));
        let d = _mm256_sub_epi8(_mm256_or_si256(v, m20), a);
        let letter = _mm256_cmpeq_epi8(_mm256_min_epu8(d, z), d);
        _mm256_blendv_epi8(v, t, letter)
    };
    let p = s.as_mut_ptr();
    let (mut i, mut j) = (0usize, s.len());
    while j - i >= 64 {
        let x = _mm256_loadu_si256(p.add(i) as *const __m256i);
        let y = _mm256_loadu_si256(p.add(j - 32) as *const __m256i);
        _mm256_storeu_si256(p.add(i) as *mut __m256i, comp_rev(y));
        _mm256_storeu_si256(p.add(j - 32) as *mut __m256i, comp_rev(x));
        i += 32;
        j -= 32;
    }
    // i + j == len throughout, so the middle maps onto itself
    revcomp_scalar(&mut s[i..j]);
}

/// Reverse complement of `s` as a new vector.
pub fn revcomp_of(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&b| COMPLEMENT[b as usize]).collect()
}

#[inline]
pub fn is_n(b: u8) -> bool {
    b | 0x20 == b'n'
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts_match_naive() {
        let mut s = Vec::new();
        for i in 0..20000u32 {
            let alpha = b"ACGTNacgtn\nRY\r-";
            s.push(alpha[(i.wrapping_mul(2654435761) >> 7) as usize % alpha.len()]);
        }
        for len in [
            0,
            1,
            31,
            32,
            33,
            255 * 32 - 1,
            255 * 32,
            255 * 32 + 1,
            s.len(),
        ] {
            let x = &s[..len];
            assert_eq!(
                count_byte(x, b'A'),
                x.iter().filter(|&&b| b == b'A').count()
            );
            assert_eq!(
                count_newlines(x),
                x.iter().filter(|&&b| b == b'\n' || b == b'\r').count()
            );
            let mut c = Comp::default();
            composition(x, &mut c);
            let cnt = |p: &dyn Fn(u8) -> bool| x.iter().filter(|&&b| p(b)).count() as u64;
            assert_eq!(c.a, cnt(&|b| b == b'A' || b == b'a'));
            assert_eq!(c.g, cnt(&|b| b == b'G' || b == b'g'));
            assert_eq!(c.n, cnt(&|b| b == b'N' || b == b'n'));
            assert_eq!(c.lower, cnt(&|b| b.is_ascii_lowercase()));
            assert_eq!(c.nl, cnt(&|b| b == b'\n' || b == b'\r'));
        }
    }

    #[test]
    fn revcomp_iupac() {
        let mut s = b"ACGTRYKMBDHVNacgtu".to_vec();
        revcomp(&mut s);
        assert_eq!(&s, b"aacgtNBDHVKMRYACGT");
        let mut odd = b"ACG".to_vec();
        revcomp(&mut odd);
        assert_eq!(&odd, b"CGT");
    }

    #[test]
    fn revcomp_simd_matches_scalar() {
        let mut x = 12345u32;
        for len in (0..300).chain([1000, 4097, 100_003]) {
            let s: Vec<u8> = (0..len)
                .map(|_| {
                    x = x.wrapping_mul(1103515245).wrapping_add(12345);
                    (x >> 16) as u8
                })
                .collect();
            let mut a = s.clone();
            let mut b = s.clone();
            revcomp(&mut a);
            revcomp_scalar(&mut b);
            assert_eq!(a, b, "len {len}");
        }
    }

    #[test]
    fn fused_gt_scan() {
        let mut s = vec![b'A'; 500];
        for i in (0..500).step_by(7) {
            s[i] = b'\n';
        }
        for at in [0usize, 1, 31, 32, 63, 64, 65, 200, 499] {
            let mut t = s.clone();
            t[at] = b'>';
            assert_eq!(find_gt_count_nl(&t), find_gt_count_nl_scalar(&t), "at {at}");
        }
        assert_eq!(find_gt_count_nl(&s), (None, count_newlines(&s)));
    }

    #[test]
    fn strip() {
        let mut o = vec![];
        strip_newlines(b"AC\r\nGT\n\nA\r", &mut o);
        assert_eq!(o, b"ACGTA");
    }
}
