//! Byte-level sequence kernels: composition, stripping line breaks,
//! reverse complement and IUPAC motif search.
//!
//! They take raw sequence (multi-line FASTA's line breaks and all) where
//! that makes sense, so a [`crate::Record::seq`] can go straight in. Only
//! printable, non-space bytes are bases ([`is_base`], as htslib reads
//! FASTA): line breaks, and spaces or tabs in a sequence line, are not.
//!
//! ```
//! use mmft::seq;
//!
//! let raw = b"ACGTN \nacgu\r\n";
//! let mut comp = mmft::Comp::default();
//! seq::composition(raw, &mut comp);
//! assert_eq!((comp.acgt(), comp.gc(), comp.n, comp.lower, comp.nl), (8, 4, 1, 4, 4));
//!
//! let mut clean = Vec::new();
//! seq::strip_non_bases(raw, &mut clean);
//! assert_eq!(clean, b"ACGTNacgu");
//! seq::revcomp(&mut clean); // IUPAC aware, case kept, U read as T
//! assert_eq!(clean, b"acgtNACGT");
//! ```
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

/// Whether byte `b` is a base: printable and not a space (`!` to `~`, C's
/// `isgraph`), which is what htslib counts as a base when it indexes FASTA.
/// Line breaks, spaces, tabs and other control or non-ASCII bytes in a
/// sequence are not bases, and every reader skips them.
///
/// ```
/// use mmft::seq::is_base;
/// assert!(is_base(b'A') && is_base(b'n') && is_base(b'*') && is_base(b'-'));
/// assert!(!is_base(b'\n') && !is_base(b'\r') && !is_base(b' ') && !is_base(b'\t'));
/// ```
#[inline(always)]
pub fn is_base(b: u8) -> bool {
    // one signed compare, which vectorises to one instruction: adding 0x5f
    // maps `!`..=`~` to -128..=-35 and every other byte above that (an
    // unsigned range test made the counting loops 2.4x slower)
    (b.wrapping_add(0x5f) as i8) < -34
}

/// The top bit of each byte of `x` (8 bytes, little-endian) that isn't a
/// base. Per byte, with the top bit cleared to `y` (so nothing carries into
/// the next byte): `y + 0x5f` reaches 0x80 from `!` up, and `y + 1` from
/// DEL up; a set top bit in `x` itself is non-ASCII.
#[inline(always)]
fn non_base_bits(x: u64) -> u64 {
    const LOW7: u64 = 0x7f7f_7f7f_7f7f_7f7f;
    const TOP: u64 = 0x8080_8080_8080_8080;
    let y = x & LOW7;
    let from_bang = y.wrapping_add(0x5f5f_5f5f_5f5f_5f5f);
    let from_del = y.wrapping_add(0x0101_0101_0101_0101);
    !(from_bang & !from_del & !x) & TOP
}

/// Position of the first byte in `s` that isn't a base ([`is_base`]).
#[inline]
pub fn find_non_base(s: &[u8]) -> Option<usize> {
    let mut words = s.chunks_exact(8);
    let mut at = 0;
    for w in &mut words {
        let m = non_base_bits(u64::from_le_bytes(w.try_into().unwrap()));
        if m != 0 {
            return Some(at + m.trailing_zeros() as usize / 8);
        }
        at += 8;
    }
    words
        .remainder()
        .iter()
        .position(|&b| !is_base(b))
        .map(|k| at + k)
}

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

/// Number of bytes that aren't bases ([`is_base`]): line breaks, and any
/// spaces or tabs.
///
/// Written out rather than left to LLVM, which vectorises a byte range
/// test poorly here (a third of the speed of the two equality tests that
/// counted only `\n` and `\r`).
#[inline]
pub fn count_non_bases(s: &[u8]) -> usize {
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx2") {
            // Safety: AVX2 support was just checked.
            return unsafe { count_non_bases_avx2(s) };
        }
    }
    count_non_bases_swar(s)
}

/// [`count_non_bases`] 8 bytes at a time, without SIMD.
fn count_non_bases_swar(s: &[u8]) -> usize {
    let mut words = s.chunks_exact(8);
    let mut n = 0usize;
    for w in &mut words {
        n += non_base_bits(u64::from_le_bytes(w.try_into().unwrap())).count_ones() as usize;
    }
    n + words.remainder().iter().filter(|&&b| !is_base(b)).count()
}

/// 128 bytes at a time, counted in byte lanes (compare results subtracted,
/// -1 per hit) and summed every 63 blocks so no lane overflows.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn count_non_bases_avx2(s: &[u8]) -> usize {
    use std::arch::x86_64::*;
    let zero = _mm256_setzero_si256();
    let p = s.as_ptr();
    let (mut i, mut n, mut acc, mut rounds) = (0usize, 0usize, zero, 0);
    while i + 128 <= s.len() {
        for k in 0..4 {
            let v = _mm256_loadu_si256(p.add(i + 32 * k) as *const __m256i);
            acc = _mm256_sub_epi8(acc, non_base_lanes(v));
        }
        rounds += 1;
        if rounds == 63 {
            n += lanes_sum(acc);
            acc = zero;
            rounds = 0;
        }
        i += 128;
    }
    n + lanes_sum(acc) + count_non_bases_swar(&s[i..])
}

/// AVX2: the sum of the 32 byte lanes of `acc`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn lanes_sum(acc: std::arch::x86_64::__m256i) -> usize {
    use std::arch::x86_64::*;
    let t = _mm256_sad_epu8(acc, _mm256_setzero_si256());
    (_mm256_extract_epi64::<0>(t)
        + _mm256_extract_epi64::<1>(t)
        + _mm256_extract_epi64::<2>(t)
        + _mm256_extract_epi64::<3>(t)) as usize
}

/// The old name of [`count_non_bases`], which it is: it counts spaces and
/// tabs too, not only `\n` and `\r`.
#[doc(hidden)]
#[inline]
pub fn count_newlines(s: &[u8]) -> usize {
    count_non_bases(s)
}

/// Base composition counts, from [`composition`]. Letters are counted in
/// either case.
#[derive(Default, Clone, Copy, Debug, PartialEq, Eq)]
pub struct Comp {
    /// A
    pub a: u64,
    /// C
    pub c: u64,
    /// G
    pub g: u64,
    /// T and U
    pub t: u64,
    /// N
    pub n: u64,
    /// lowercase (soft-masked) letters, of any kind
    pub lower: u64,
    /// bytes that aren't bases ([`is_base`]): line breaks (`\n`, `\r`),
    /// and any spaces or tabs
    pub nl: u64,
}

impl Comp {
    /// G + C.
    pub fn gc(&self) -> u64 {
        self.g + self.c
    }

    /// A + C + G + T: what `mmft gc` divides by, so GC% ignores N and
    /// other IUPAC codes.
    pub fn acgt(&self) -> u64 {
        self.a + self.c + self.g + self.t
    }

    /// Adds another count to this one (as for consecutive pieces).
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
                    nl[i] += !is_base(b) as u8;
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
                out.nl += !is_base(b) as u64;
            }
        }
    }
}

/// AVX2: 0xff in each byte lane of `v` that isn't a base ([`is_base`]).
/// Adding 0x5f maps the bases, 0x21..=0x7e, to -128..=-35 as signed bytes,
/// and every other byte above that.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn non_base_lanes(v: std::arch::x86_64::__m256i) -> std::arch::x86_64::__m256i {
    use std::arch::x86_64::*;
    _mm256_cmpgt_epi8(
        _mm256_add_epi8(v, _mm256_set1_epi8(0x5f)),
        _mm256_set1_epi8(-35),
    )
}

/// Position of the first `>` in `s` (None if absent) and the number of
/// bytes before it that aren't bases (line breaks, spaces), in one pass.
#[doc(hidden)]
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
        Some(i) => (Some(i), count_non_bases(&s[..i])),
        None => (None, count_non_bases(s)),
    }
}

/// 128 bytes at a time: `>` is tested for once per block (four compares
/// ORed), and non-bases are counted in byte lanes (compare results
/// subtracted, -1 per hit), summed every 63 blocks so no lane overflows.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn find_gt_count_nl_avx2(s: &[u8]) -> (Option<usize>, usize) {
    use std::arch::x86_64::*;
    let gt = _mm256_set1_epi8(b'>' as i8);
    let zero = _mm256_setzero_si256();
    let p = s.as_ptr();
    let breaks = |v: __m256i| non_base_lanes(v);
    let lanes_sum = |acc: __m256i| -> usize {
        let t = _mm256_sad_epu8(acc, zero);
        (_mm256_extract_epi64::<0>(t)
            + _mm256_extract_epi64::<1>(t)
            + _mm256_extract_epi64::<2>(t)
            + _mm256_extract_epi64::<3>(t)) as usize
    };
    let mut i = 0usize;
    let mut n = 0usize;
    let mut acc = zero;
    let mut rounds = 0;
    while i + 128 <= s.len() {
        let v0 = _mm256_loadu_si256(p.add(i) as *const __m256i);
        let v1 = _mm256_loadu_si256(p.add(i + 32) as *const __m256i);
        let v2 = _mm256_loadu_si256(p.add(i + 64) as *const __m256i);
        let v3 = _mm256_loadu_si256(p.add(i + 96) as *const __m256i);
        let g = _mm256_or_si256(
            _mm256_or_si256(_mm256_cmpeq_epi8(v0, gt), _mm256_cmpeq_epi8(v1, gt)),
            _mm256_or_si256(_mm256_cmpeq_epi8(v2, gt), _mm256_cmpeq_epi8(v3, gt)),
        );
        if _mm256_testz_si256(g, g) == 0 {
            break; // the block holds a '>': finish it exactly below
        }
        acc = _mm256_sub_epi8(acc, breaks(v0));
        acc = _mm256_sub_epi8(acc, breaks(v1));
        acc = _mm256_sub_epi8(acc, breaks(v2));
        acc = _mm256_sub_epi8(acc, breaks(v3));
        rounds += 1;
        if rounds == 63 {
            n += lanes_sum(acc);
            acc = zero;
            rounds = 0;
        }
        i += 128;
    }
    n += lanes_sum(acc);
    let (hit, m) = find_gt_count_nl_scalar(&s[i..]);
    (hit.map(|h| h + i), n + m)
}

/// Calls `f(p, k)` for every `\n` in `s`, with its position and the number
/// of other bytes before it that aren't bases (`\r`, spaces, tabs); returns
/// the total number of those.
#[doc(hidden)]
#[inline]
pub fn line_ends<F: FnMut(usize, usize)>(s: &[u8], f: F) -> usize {
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx2") {
            // Safety: AVX2 support was just checked.
            return unsafe { line_ends_avx2(s, f) };
        }
    }
    line_ends_scalar(s, 0, 0, f)
}

fn line_ends_scalar<F: FnMut(usize, usize)>(
    s: &[u8],
    from: usize,
    mut cr: usize,
    mut f: F,
) -> usize {
    for (p, &x) in s.iter().enumerate().skip(from) {
        if x == b'\n' {
            f(p, cr);
        } else if !is_base(x) {
            cr += 1;
        }
    }
    cr
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn line_ends_avx2<F: FnMut(usize, usize)>(s: &[u8], mut f: F) -> usize {
    use std::arch::x86_64::*;
    let nl = _mm256_set1_epi8(b'\n' as i8);
    let p = s.as_ptr();
    let mask = |v: __m256i| _mm256_movemask_epi8(v) as u32 as u64;
    let (mut i, mut cr) = (0usize, 0usize);
    while i + 64 <= s.len() {
        let a = _mm256_loadu_si256(p.add(i) as *const __m256i);
        let b = _mm256_loadu_si256(p.add(i + 32) as *const __m256i);
        let mut nlm = mask(_mm256_cmpeq_epi8(a, nl)) | (mask(_mm256_cmpeq_epi8(b, nl)) << 32);
        // the other non-bases (`\r`, spaces): all of them but the `\n`s
        let crm = (mask(non_base_lanes(a)) | (mask(non_base_lanes(b)) << 32)) ^ nlm;
        if crm == 0 {
            // the usual block: nothing to count before each line end
            while nlm != 0 {
                f(i + nlm.trailing_zeros() as usize, cr);
                nlm &= nlm - 1;
            }
        } else {
            while nlm != 0 {
                let k = nlm.trailing_zeros();
                f(
                    i + k as usize,
                    cr + (crm & ((1u64 << k) - 1)).count_ones() as usize,
                );
                nlm &= nlm - 1;
            }
            cr += crm.count_ones() as usize;
        }
        i += 64;
    }
    line_ends_scalar(s, i, cr, f)
}

/// Appends the bases of `src` to `out`: every byte that isn't one
/// ([`is_base`]: line breaks, spaces, tabs) is left out, the bytes
/// [`count_non_bases`] counts, so lengths always agree.
#[inline]
pub fn strip_non_bases(src: &[u8], out: &mut Vec<u8>) {
    strip_into::<false>(src, out)
}

/// The old name of [`strip_non_bases`], which it is: it drops spaces and
/// tabs too, not only `\n` and `\r`.
#[doc(hidden)]
#[inline]
pub fn strip_newlines(src: &[u8], out: &mut Vec<u8>) {
    strip_non_bases(src, out)
}

/// Like [`strip_non_bases`], but each base is replaced by its class bit for
/// motif matching: A=1 C=2 G=4 T=8 N=16 (either case), anything else 0.
#[inline]
pub fn strip_classify(src: &[u8], out: &mut Vec<u8>) {
    strip_into::<true>(src, out)
}

#[inline]
fn strip_into<const CLASSIFY: bool>(src: &[u8], out: &mut Vec<u8>) {
    out.reserve(src.len());
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx2") {
            let len = out.len();
            // Safety: AVX2 was just checked; `out` has room for src.len()
            // more bytes and the kernel writes at most that many.
            unsafe {
                let n = strip_avx2::<CLASSIFY>(src, out.as_mut_ptr().add(len));
                out.set_len(len + n);
            }
            return;
        }
    }
    let start = out.len();
    strip_scalar(src, out);
    if CLASSIFY {
        for b in &mut out[start..] {
            *b = CLASS[*b as usize];
        }
    }
}

fn strip_scalar(src: &[u8], out: &mut Vec<u8>) {
    let mut s = src;
    while let Some(i) = find_non_base(s) {
        out.extend_from_slice(&s[..i]);
        s = &s[i + 1..];
    }
    out.extend_from_slice(s);
}

/// Raw bytes per piece in `clean_pieces`/`revcomp_pieces`: small enough
/// that a piece stays in L2 cache while it is transformed and written.
pub const PIECE: usize = 1 << 16;

/// Calls `f` with the clean sequence (bases only) of `raw` in order, one
/// cache-sized piece at a time (in `buf`, which `f` may modify).
#[inline]
pub fn clean_pieces<E, F>(raw: &[u8], buf: &mut Vec<u8>, mut f: F) -> Result<(), E>
where
    F: FnMut(&mut Vec<u8>) -> Result<(), E>,
{
    for w in raw.chunks(PIECE) {
        buf.clear();
        strip_non_bases(w, buf);
        if !buf.is_empty() {
            f(buf)?;
        }
    }
    Ok(())
}

/// Like [`clean_pieces`], for the reverse complement: pieces come from the
/// end of `raw`, each already reverse-complemented, so writing them in
/// turn writes the reverse complement of a sequence of any length.
///
/// ```
/// let raw = b"AAACG\nTT\n";
/// let (mut buf, mut rc) = (Vec::new(), Vec::new());
/// mmft::seq::revcomp_pieces(raw, &mut buf, |piece| {
///     rc.extend_from_slice(piece);
///     Ok::<(), std::io::Error>(())
/// })?;
/// assert_eq!(rc, b"AACGTTT");
/// # Ok::<(), std::io::Error>(())
/// ```
#[inline]
pub fn revcomp_pieces<E, F>(raw: &[u8], buf: &mut Vec<u8>, mut f: F) -> Result<(), E>
where
    F: FnMut(&mut Vec<u8>) -> Result<(), E>,
{
    for w in raw.rchunks(PIECE) {
        buf.clear();
        strip_non_bases(w, buf);
        if !buf.is_empty() {
            revcomp(buf);
            f(buf)?;
        }
    }
    Ok(())
}

/// Calls `f` with each run of bases in `src`, between line breaks or
/// spaces (skipping empties).
#[inline]
pub fn for_each_piece<F: FnMut(&[u8])>(src: &[u8], mut f: F) {
    for piece in src.split(|&b| !is_base(b)) {
        if !piece.is_empty() {
            f(piece);
        }
    }
}

const fn make_class() -> [u8; 256] {
    let mut t = [0u8; 256];
    let pairs: [(u8, u8); 5] = [(b'A', 1), (b'C', 2), (b'G', 4), (b'T', 8), (b'N', 16)];
    let mut k = 0;
    while k < pairs.len() {
        t[pairs[k].0 as usize] = pairs[k].1;
        t[(pairs[k].0 + 32) as usize] = pairs[k].1;
        k += 1;
    }
    t
}

/// Base -> class bit for motif matching (see `strip_classify`).
pub static CLASS: [u8; 256] = make_class();

/// Copies the bases of `src` to `dst` (classifying them if asked), 32 bytes
/// at a time: a block of bases only is one store; otherwise each piece
/// between non-bases is one (overlapping) store. Returns the bytes
/// written. `dst` must have room for `src.len()` bytes.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn strip_avx2<const CLASSIFY: bool>(src: &[u8], dst: *mut u8) -> usize {
    use std::arch::x86_64::*;
    let n = src.len();
    let p = src.as_ptr();
    // classes by low nibble, valid only where the (upper-cased) byte is the
    // letter expected for that nibble: A=0x41 C=0x43 T=0x54 G=0x47 N=0x4e
    let mut cls_t = [0u8; 32];
    let mut exp_t = [0xffu8; 32];
    for (l, c) in [(b'A', 1u8), (b'C', 2), (b'G', 4), (b'T', 8), (b'N', 16)] {
        let lo = (l & 0x0f) as usize;
        cls_t[lo] = c;
        cls_t[lo + 16] = c;
        exp_t[lo] = l;
        exp_t[lo + 16] = l;
    }
    let cls_v = _mm256_loadu_si256(cls_t.as_ptr() as *const __m256i);
    let exp_v = _mm256_loadu_si256(exp_t.as_ptr() as *const __m256i);
    let up = _mm256_set1_epi8(0xdfu8 as i8);
    let m0f = _mm256_set1_epi8(0x0f);
    let map = |v: __m256i| -> __m256i {
        if CLASSIFY {
            let x = _mm256_and_si256(v, up);
            let lo = _mm256_and_si256(x, m0f);
            let ok = _mm256_cmpeq_epi8(x, _mm256_shuffle_epi8(exp_v, lo));
            _mm256_and_si256(_mm256_shuffle_epi8(cls_v, lo), ok)
        } else {
            v
        }
    };
    let (mut i, mut o) = (0usize, 0usize);
    // o <= i, and i + 64 <= n: every 32-byte load and store stays in bounds
    while i + 64 <= n {
        let v = _mm256_loadu_si256(p.add(i) as *const __m256i);
        let mut m = _mm256_movemask_epi8(non_base_lanes(v)) as u32;
        if m == 0 {
            _mm256_storeu_si256(dst.add(o) as *mut __m256i, map(v));
            o += 32;
            i += 32;
            continue;
        }
        let mut start = 0usize;
        while m != 0 {
            let k = m.trailing_zeros() as usize;
            let piece = _mm256_loadu_si256(p.add(i + start) as *const __m256i);
            _mm256_storeu_si256(dst.add(o) as *mut __m256i, map(piece));
            o += k - start;
            start = k + 1;
            m &= m - 1;
        }
        let piece = _mm256_loadu_si256(p.add(i + start) as *const __m256i);
        _mm256_storeu_si256(dst.add(o) as *mut __m256i, map(piece));
        o += 32 - start;
        i += 32;
    }
    while i < n {
        let b = *p.add(i);
        if is_base(b) {
            *dst.add(o) = if CLASSIFY { CLASS[b as usize] } else { b };
            o += 1;
        }
        i += 1;
    }
    o
}

/// A motif as one class set per position, for [`motif_scan`]: A, C, G,
/// T/U and the IUPAC codes (R, Y, S, W, K, M, B, D, H, V, N), uppercase.
/// `N` also matches an N in the sequence; other codes match only A/C/G/T.
/// Anything else is an error.
pub fn motif_classes(p: &[u8]) -> anyhow::Result<Vec<u8>> {
    p.iter()
        .map(|&b| {
            Ok(match b {
                b'A' => 1,
                b'C' => 2,
                b'G' => 4,
                b'T' | b'U' => 8,
                b'R' => 1 | 4,
                b'Y' => 2 | 8,
                b'S' => 2 | 4,
                b'W' => 1 | 8,
                b'K' => 4 | 8,
                b'M' => 1 | 2,
                b'B' => 2 | 4 | 8,
                b'D' => 1 | 4 | 8,
                b'H' => 1 | 2 | 8,
                b'V' => 1 | 2 | 4,
                b'N' => 1 | 2 | 4 | 8 | 16,
                _ => anyhow::bail!("pattern has a non-IUPAC character {:?}", b as char),
            })
        })
        .collect()
}

/// Motif search over a classified sequence ([`strip_classify`]). `cls` must
/// hold `n` classes followed by at least 32 + the longest pattern zero
/// bytes. Each pattern is a class set per position ([`motif_classes`]).
/// For every block of 32 start positions, calls `f(pattern index, block
/// start, hit bits)` when a pattern matches somewhere in the block (bit k
/// = a hit at start + k). Several patterns (a motif and its reverse
/// complement, say) cost little more than one.
///
/// ```
/// use mmft::seq;
///
/// let mut cls = Vec::new();
/// seq::strip_classify(b"ACCCTAA\nCCCTAACCCTGAGG\n", &mut cls);
/// let n = cls.len();
/// let pats = [seq::motif_classes(b"CCCTRA")?]; // R = A or G
/// cls.resize(n + 32 + pats[0].len(), 0);
/// let mut hits = Vec::new();
/// seq::motif_scan(&cls, n, &pats, |_pat, start, mut bits| {
///     while bits != 0 {
///         hits.push(start + bits.trailing_zeros() as usize);
///         bits &= bits - 1;
///     }
/// });
/// assert_eq!(hits, [1, 7, 13]);
/// # Ok::<(), anyhow::Error>(())
/// ```
pub fn motif_scan<F: FnMut(usize, usize, u32)>(cls: &[u8], n: usize, pats: &[Vec<u8>], mut f: F) {
    let longest = pats.iter().map(|p| p.len()).max().unwrap_or(0);
    assert!(cls.len() >= n + longest + 32);
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx2") {
            // Safety: AVX2 checked; the padding was asserted above.
            unsafe { motif_scan_avx2(cls, n, pats, &mut f) };
            return;
        }
    }
    motif_scan_scalar(cls, n, pats, &mut f)
}

fn motif_scan_scalar<F: FnMut(usize, usize, u32)>(
    cls: &[u8],
    n: usize,
    pats: &[Vec<u8>],
    f: &mut F,
) {
    let mut j = 0;
    while j < n {
        for (k, p) in pats.iter().enumerate() {
            let mut bits = 0u32;
            for b in 0..32.min(n - j) {
                let at = j + b;
                if !p.is_empty()
                    && at + p.len() <= n
                    && p.iter().enumerate().all(|(i, &c)| cls[at + i] & c != 0)
                {
                    bits |= 1 << b;
                }
            }
            if bits != 0 {
                f(k, j, bits);
            }
        }
        j += 32;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn motif_scan_avx2<F: FnMut(usize, usize, u32)>(
    cls: &[u8],
    n: usize,
    pats: &[Vec<u8>],
    f: &mut F,
) {
    use std::arch::x86_64::*;
    let p = cls.as_ptr();
    let zero = _mm256_setzero_si256();
    // per pattern: class broadcasts, and the last valid start
    let vecs: Vec<(Vec<__m256i>, usize)> = pats
        .iter()
        .filter(|pat| !pat.is_empty() && pat.len() <= n)
        .map(|pat| {
            let v = pat.iter().map(|&c| _mm256_set1_epi8(c as i8)).collect();
            (v, n - pat.len())
        })
        .collect();
    let ids: Vec<usize> = (0..pats.len())
        .filter(|&k| !pats[k].is_empty() && pats[k].len() <= n)
        .collect();
    let mut j = 0;
    while j < n {
        let q = p.add(j);
        for (&k, (pv, last)) in ids.iter().zip(&vecs) {
            if j > *last {
                continue;
            }
            // a byte of `miss` is set where that start fails some position
            let miss_at = |i: usize| {
                let v = _mm256_loadu_si256(q.add(i) as *const __m256i);
                _mm256_cmpeq_epi8(_mm256_and_si256(v, pv[i]), zero)
            };
            let m = pv.len();
            let mut miss = miss_at(0);
            let mut i = 1;
            // the first four positions without branching; most blocks end here
            while i < m.min(4) {
                miss = _mm256_or_si256(miss, miss_at(i));
                i += 1;
            }
            let mut bits = !(_mm256_movemask_epi8(miss) as u32);
            while bits != 0 && i < m {
                let end = (i + 4).min(m);
                while i < end {
                    miss = _mm256_or_si256(miss, miss_at(i));
                    i += 1;
                }
                bits = !(_mm256_movemask_epi8(miss) as u32);
            }
            if *last - j < 31 {
                bits &= (1u32 << (*last - j + 1)) - 1;
            }
            if bits != 0 {
                f(k, j, bits);
            }
        }
        j += 32;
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
#[cfg(target_arch = "x86_64")]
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
#[cfg(target_arch = "x86_64")]
static COMP_LO: [u8; 32] = nibble_table(0x40);
#[cfg(target_arch = "x86_64")]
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

/// Whether `b` is N or n.
#[inline]
pub fn is_n(b: u8) -> bool {
    b | 0x20 == b'n'
}

#[cfg(test)]
mod tests {
    use super::*;

    /// C's isgraph, written out: the bytes htslib counts as bases.
    fn graph(b: u8) -> bool {
        (0x21..=0x7e).contains(&b)
    }

    #[test]
    fn every_byte_is_a_base_or_not_as_htslib_says() {
        let all: Vec<u8> = (0..=255u8).collect();
        for b in 0..=255u8 {
            assert_eq!(is_base(b), graph(b), "byte {b:#x}");
        }
        // each byte value at every offset of a 64-byte block, so the SIMD
        // lanes and the scalar tails all see it
        for b in 0..=255u8 {
            for at in 0..64 {
                let mut s = vec![b'A'; 200];
                s[at] = b;
                s[at + 100] = b;
                let n = if graph(b) { 0 } else { 2 };
                assert_eq!(count_non_bases(&s), n, "byte {b:#x} at {at}");
                assert_eq!(count_non_bases_swar(&s), n, "byte {b:#x} at {at}");
                let mut c = Comp::default();
                composition(&s, &mut c);
                assert_eq!(c.nl, n as u64);
                let mut o = Vec::new();
                strip_non_bases(&s, &mut o);
                assert_eq!(o.len(), 200 - n);
                let mut k = Vec::new();
                strip_classify(&s, &mut k);
                assert_eq!(k.len(), 200 - n);
                assert_eq!(find_non_base(&s), (!graph(b)).then_some(at));
                if b != b'>' {
                    assert_eq!(find_gt_count_nl(&s), (None, n), "byte {b:#x} at {at}");
                }
                if b != b'\n' {
                    let mut ends = 0;
                    assert_eq!(line_ends(&s, |_, _| ends += 1), n);
                    assert_eq!(ends, 0);
                }
            }
        }
        assert_eq!(count_non_bases(&all), 256 - 94);
    }

    #[test]
    fn counts_match_naive() {
        let mut s = Vec::new();
        for i in 0..20000u32 {
            let alpha = b"ACGTNacgtn\nRY\r- \t\x7f\xa0~!";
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
            assert_eq!(count_non_bases(x), x.iter().filter(|&&b| !graph(b)).count());
            let mut c = Comp::default();
            composition(x, &mut c);
            let cnt = |p: &dyn Fn(u8) -> bool| x.iter().filter(|&&b| p(b)).count() as u64;
            assert_eq!(c.a, cnt(&|b| b == b'A' || b == b'a'));
            assert_eq!(c.g, cnt(&|b| b == b'G' || b == b'g'));
            assert_eq!(c.n, cnt(&|b| b == b'N' || b == b'n'));
            assert_eq!(c.lower, cnt(&|b| b.is_ascii_lowercase()));
            assert_eq!(c.nl, cnt(&|b| !graph(b)));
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
    fn line_ends_match_naive() {
        let mut x = 3u32;
        for len in [0usize, 1, 63, 64, 65, 200, 5000] {
            let s: Vec<u8> = (0..len)
                .map(|_| {
                    x = x.wrapping_mul(1103515245).wrapping_add(12345);
                    b"AC\n\rG \t\xff"[(x >> 16) as usize % 8]
                })
                .collect();
            let mut got = vec![];
            let total = line_ends(&s, |p, cr| got.push((p, cr)));
            let mut want = vec![];
            let mut cr = 0;
            for (p, &b) in s.iter().enumerate() {
                if b == b'\n' {
                    want.push((p, cr));
                } else if !graph(b) {
                    cr += 1;
                }
            }
            assert_eq!((got, total), (want, cr), "len {len}");
        }
    }

    #[test]
    fn fused_gt_scan_long() {
        let mut x = 7u32;
        for len in [0usize, 127, 128, 129, 255 * 128, 63 * 128 + 5, 100_000] {
            let mut s: Vec<u8> = (0..len)
                .map(|_| {
                    x = x.wrapping_mul(1103515245).wrapping_add(12345);
                    b"ACGT\n\rNa \t"[(x >> 16) as usize % 10]
                })
                .collect();
            assert_eq!(
                find_gt_count_nl(&s),
                find_gt_count_nl_scalar(&s),
                "len {len}"
            );
            for at in [0, len / 3, len.saturating_sub(1)] {
                if at < len {
                    let keep = s[at];
                    s[at] = b'>';
                    assert_eq!(
                        find_gt_count_nl(&s),
                        find_gt_count_nl_scalar(&s),
                        "len {len} at {at}"
                    );
                    s[at] = keep;
                }
            }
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
        assert_eq!(find_gt_count_nl(&s), (None, count_non_bases(&s)));
    }

    #[test]
    fn motif_scan_matches_naive() {
        let mut x = 5u32;
        let mut rnd = || {
            x = x.wrapping_mul(1103515245).wrapping_add(12345);
            (x >> 16) as usize
        };
        let pats: Vec<Vec<u8>> = vec![
            vec![1, 1],
            vec![4, 31, 2],
            vec![8, 8, 1, 4, 4, 4],
            vec![16],
            (0..40).map(|i| [1, 2, 4, 8][i % 4] | 16).collect(),
        ];
        for len in (0..100).chain([255, 1000, 4097]) {
            let raw: Vec<u8> = (0..len).map(|_| b"ACGTNacgtnR\n"[rnd() % 12]).collect();
            let mut cls = Vec::new();
            strip_classify(&raw, &mut cls);
            let want_cls: Vec<u8> = raw
                .iter()
                .filter(|&&b| b != b'\n')
                .map(|&b| CLASS[b as usize])
                .collect();
            assert_eq!(cls, want_cls);
            let n = cls.len();
            cls.resize(n + 72, 0);
            let mut naive = vec![];
            for (k, p) in pats.iter().enumerate() {
                for at in 0..n {
                    if at + p.len() <= n && p.iter().enumerate().all(|(i, &c)| cls[at + i] & c != 0)
                    {
                        naive.push((k, at));
                    }
                }
            }
            fn push(hits: &mut Vec<(usize, usize)>, k: usize, j: usize, mut bits: u32) {
                while bits != 0 {
                    hits.push((k, j + bits.trailing_zeros() as usize));
                    bits &= bits - 1;
                }
            }
            let (mut a, mut b) = (vec![], vec![]);
            motif_scan(&cls, n, &pats, |k, j, bits| push(&mut a, k, j, bits));
            motif_scan_scalar(&cls, n, &pats, &mut |k, j, bits| push(&mut b, k, j, bits));
            a.sort_unstable();
            b.sort_unstable();
            naive.sort_unstable();
            assert_eq!(a, naive, "len {len}");
            assert_eq!(b, naive, "len {len}");
        }
    }

    #[test]
    fn strip() {
        let mut o = vec![];
        strip_non_bases(b"AC\r\nGT \n\nA\t\r", &mut o);
        assert_eq!(o, b"ACGTA");
        // SIMD and scalar paths agree with a naive filter, for every line
        // layout (dense breaks, CRLF, none) and length, appending to `out`
        let mut x = 99u32;
        for density in [0u8, 1, 3, 40, 128, 255] {
            for len in (0..200).chain([1000, 4099, 70_001]) {
                let s: Vec<u8> = (0..len)
                    .map(|_| {
                        x = x.wrapping_mul(1103515245).wrapping_add(12345);
                        let r = (x >> 16) as u8;
                        if r < density / 2 {
                            b'\n'
                        } else if r < density {
                            b"\r \t\x00\x80"[r as usize % 5]
                        } else {
                            b"ACGTN"[r as usize % 5]
                        }
                    })
                    .collect();
                let want: Vec<u8> = b"xy"
                    .iter()
                    .chain(s.iter().filter(|&&b| graph(b)))
                    .copied()
                    .collect();
                let mut a = b"xy".to_vec();
                strip_non_bases(&s, &mut a);
                assert_eq!(a, want, "len {len} density {density}");
                let mut b = b"xy".to_vec();
                strip_scalar(&s, &mut b);
                assert_eq!(b, want);
            }
        }
    }
}
