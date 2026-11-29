//! DEFLATE (RFC 1951) inside gzip (RFC 1952), decoded block by block from
//! any bit where a block starts: the part of [`super::gzip`] that lets
//! plain gzip be read on several threads.
//!
//! [`Inflater::block`] decodes one block into a `Vec<u8>` or a `Vec<u16>`.
//! A `u8` buffer starts with the history the stream may copy from (up to
//! 32 KiB). A `u16` buffer starts with [`WINDOW`] *markers* instead,
//! `256 + i` standing for the `i`-th byte of the 32 KiB before the first
//! block, which aren't known yet: copies from them copy the markers, to be
//! replaced once that window is known. This is how a thread can decode the
//! middle of a file before the threads before it are done (as in pugz and
//! rapidgzip). [`Inflater::probe`] tells whether a block could start at a
//! bit, to find where to begin.
//!
//! Corrupt or truncated input is an error, never a panic or a read out of
//! bounds; codes are accepted or refused as zlib does.

use anyhow::{bail, Result};
use std::sync::OnceLock;

/// How far back a deflate stream may copy from.
pub(crate) const WINDOW: usize = 32768;
/// Bits looked up at once: litlen codes up to 11 bits take one look-up,
/// longer ones (to 15) a second, in a subtable.
const LIT_BITS: u32 = 11;
const DIST_BITS: u32 = 8;
const PRE_BITS: u32 = 7;

// A table entry (u32): bits 0-3 how many bits to consume at this level;
// 4-7 extra bits (lengths, distances) or subtable bits; flags; bits 16-31
// the value (literal, length or distance base, subtable start).
const LEN_MASK: u32 = 0xf;
const LIT: u32 = 1 << 8;
const SUB: u32 = 1 << 9;
const EOB: u32 = 1 << 10;
const BAD: u32 = 1 << 11;

const LEN_BASE: [u16; 29] = [
    3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131,
    163, 195, 227, 258,
];
const LEN_EXTRA: [u8; 29] = [
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0,
];
const DIST_BASE: [u16; 30] = [
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537,
    2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577,
];
const DIST_EXTRA: [u8; 30] = [
    0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13,
    13,
];
/// The order code-length code lengths are stored in.
const PRE_ORDER: [usize; 19] = [
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
];

/// What an output buffer holds: bytes, or bytes and markers.
pub(crate) trait Sym: Copy + Send + 'static {
    fn lit(b: u8) -> Self;
}

impl Sym for u8 {
    #[inline(always)]
    fn lit(b: u8) -> u8 {
        b
    }
}

impl Sym for u16 {
    #[inline(always)]
    fn lit(b: u8) -> u16 {
        b as u16
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Code {
    Pre,
    Lit,
    Dist,
}

fn sym_entry(kind: Code, s: usize) -> u32 {
    match kind {
        Code::Pre => (s as u32) << 16,
        Code::Lit if s < 256 => LIT | (s as u32) << 16,
        Code::Lit if s == 256 => EOB,
        Code::Lit if s < 286 => (LEN_BASE[s - 257] as u32) << 16 | (LEN_EXTRA[s - 257] as u32) << 4,
        Code::Dist if s < 30 => (DIST_BASE[s] as u32) << 16 | (DIST_EXTRA[s] as u32) << 4,
        _ => BAD,
    }
}

/// Builds the decoding table for code lengths `lens`, as zlib accepts them:
/// an over-subscribed code is refused, and so is an incomplete one unless it
/// is a single code of length 1 (and not the code-length code). No codes at
/// all gives a table that only refuses.
fn build(table: &mut Vec<u32>, lens: &[u8], bits: u32, kind: Code) -> bool {
    let mut count = [0u16; 16];
    for &l in lens {
        count[l as usize] += 1;
    }
    count[0] = 0;
    table.clear();
    table.resize(1 << bits, BAD);
    let Some(max) = (1..16).rev().find(|&l| count[l] != 0) else {
        return true;
    };
    let mut left: i32 = 1;
    for &c in &count[1..] {
        left = (left << 1) - c as i32;
        if left < 0 {
            return false;
        }
    }
    if left > 0 && (kind == Code::Pre || max != 1) {
        return false;
    }
    // canonical codes, bit-reversed (deflate sends codes from their top bit)
    let mut next = [0u16; 16];
    let mut code = 0u16;
    for l in 1..16 {
        code = (code + count[l - 1]) << 1;
        next[l] = code;
    }
    let mut rev = [0u16; 320];
    for (s, &l) in lens.iter().enumerate() {
        if l > 0 {
            let c = next[l as usize];
            next[l as usize] += 1;
            rev[s] = c.reverse_bits() >> (16 - l as u32);
        }
    }
    let tmask = (1usize << bits) - 1;
    // subtables, one per first-`bits` prefix of the longer codes
    let mut sub = [0u8; 1 << LIT_BITS];
    for (s, &l) in lens.iter().enumerate() {
        if l as u32 > bits {
            let p = rev[s] as usize & tmask;
            sub[p] = sub[p].max(l - bits as u8);
        }
    }
    for p in 0..=tmask {
        if sub[p] > 0 {
            let start = table.len() as u32;
            table.resize(table.len() + (1 << sub[p]), BAD);
            table[p] = SUB | bits | (sub[p] as u32) << 4 | start << 16;
        }
    }
    for (s, &l) in lens.iter().enumerate() {
        if l == 0 {
            continue;
        }
        let (e, l, r) = (sym_entry(kind, s), l as u32, rev[s] as usize);
        if l <= bits {
            let mut i = r;
            while i <= tmask {
                table[i] = e | l;
                i += 1 << l;
            }
        } else {
            let t = table[r & tmask];
            let (start, sb) = ((t >> 16) as usize, (t >> 4) & 0xf);
            let mut i = r >> bits;
            while i < 1 << sb {
                table[start + i] = e | (l - bits);
                i += 1 << (l - bits);
            }
        }
    }
    true
}

struct Fixed {
    lit: Vec<u32>,
    dist: Vec<u32>,
}

fn fixed() -> &'static Fixed {
    static F: OnceLock<Fixed> = OnceLock::new();
    F.get_or_init(|| {
        let mut lens = [8u8; 288];
        lens[144..256].fill(9);
        lens[256..280].fill(7);
        let (mut lit, mut dist) = (Vec::new(), Vec::new());
        assert!(build(&mut lit, &lens, LIT_BITS, Code::Lit));
        assert!(build(&mut dist, &[5u8; 32], DIST_BITS, Code::Dist));
        Fixed { lit, dist }
    })
}

/// The input and the bits read ahead of it: bit `i` of `buf` is input bit
/// `bitpos() + i`; past the end of the data, the input reads as zeros.
struct Bits<'a> {
    data: &'a [u8],
    pos: usize,
    buf: u64,
    n: u32,
}

impl<'a> Bits<'a> {
    fn at(data: &'a [u8], bit: u64) -> Self {
        let mut b = Bits {
            data,
            pos: (bit / 8) as usize,
            buf: 0,
            n: 0,
        };
        b.refill();
        b.drop((bit % 8) as u32);
        b
    }

    fn bitpos(&self) -> u64 {
        self.pos as u64 * 8 - self.n as u64
    }

    /// At least 56 bits in `buf`.
    #[inline(always)]
    fn refill(&mut self) {
        if self.pos + 8 <= self.data.len() {
            let w = u64::from_le_bytes(self.data[self.pos..self.pos + 8].try_into().unwrap());
            self.buf |= w << self.n;
            self.pos += ((63 - self.n) >> 3) as usize;
            self.n |= 56;
        } else {
            while self.n <= 56 {
                let x = self.data.get(self.pos).copied().unwrap_or(0);
                self.buf |= (x as u64) << self.n;
                self.pos += 1;
                self.n += 8;
            }
        }
    }

    #[inline(always)]
    fn drop(&mut self, k: u32) {
        self.buf >>= k;
        self.n -= k;
    }

    /// The next `k` bits (`k` ≤ the bits in `buf`).
    #[inline(always)]
    fn take(&mut self, k: u32) -> u32 {
        let v = (self.buf & ((1u64 << k) - 1)) as u32;
        self.drop(k);
        v
    }

    /// Moves to byte `b` (reading starts afresh there).
    fn seek_byte(&mut self, b: usize) {
        self.pos = b;
        self.buf = 0;
        self.n = 0;
    }

    /// Skips to the next byte boundary and returns that byte's offset.
    fn align(&mut self) -> usize {
        let b = self.bitpos().div_ceil(8) as usize;
        self.seek_byte(b);
        b
    }

    /// Whether reading went past the end of the data.
    fn past_end(&self) -> bool {
        self.bitpos() > self.data.len() as u64 * 8
    }
}

fn truncated() -> anyhow::Error {
    anyhow::anyhow!("gzip input is truncated (unexpected end of compressed data)")
}

/// What [`Inflater::member_header`] gives when the bytes after a member
/// (this many) aren't another member. gzip ignores such bytes with a
/// warning; only a decoder whose position is known (not a guess) may
/// conclude the input has ended.
#[derive(Debug)]
pub(crate) struct Trailing(pub(crate) usize);

impl std::fmt::Display for Trailing {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} bytes after the last gzip member are not gzip data",
            self.0
        )
    }
}

impl std::error::Error for Trailing {}

/// The warning for [`Trailing`] bytes, as gzip gives it.
pub(crate) fn warn_trailing(n: u64) {
    eprintln!(
        "mmft: warning: ignored {n} bytes after the last gzip member (not gzip data), as gzip does"
    );
}

/// Decodes from any bit where a deflate block starts; see the module docs.
pub(crate) struct Inflater<'a> {
    bits: Bits<'a>,
    lit: Vec<u32>,
    dist: Vec<u32>,
    pre: Vec<u32>,
    lens: [u8; 320],
}

impl<'a> Inflater<'a> {
    /// A decoder of `data` from bit `bit`.
    pub(crate) fn new(data: &'a [u8], bit: u64) -> Self {
        Inflater {
            bits: Bits::at(data, bit),
            lit: Vec::with_capacity(4096),
            dist: Vec::with_capacity(1024),
            pre: Vec::with_capacity(128),
            lens: [0; 320],
        }
    }

    /// The bit it will read next.
    pub(crate) fn bitpos(&self) -> u64 {
        self.bits.bitpos()
    }

    /// Moves to bit `bit`.
    pub(crate) fn seek(&mut self, bit: u64) {
        self.bits = Bits::at(self.bits.data, bit);
    }

    /// Reads a gzip member header at the next byte boundary, leaving the
    /// decoder at its first block; false at the end of the data (or of
    /// zero padding after the last member, which gzip also allows).
    pub(crate) fn member_header(&mut self) -> Result<bool> {
        let d = self.bits.data;
        let b = self.bits.align();
        if d.len() <= b || d[b..].iter().all(|&x| x == 0) {
            return Ok(false);
        }
        let h = &d[b..];
        if h.len() < 2 || h[0] != 0x1f || h[1] != 0x8b {
            if b > 0 {
                // after a member: not another one (the caller decides)
                return Err(anyhow::Error::new(Trailing(h.len())));
            }
            bail!("invalid gzip header");
        }
        if h.len() < 10 {
            return Err(truncated());
        }
        if h[2] != 8 {
            bail!("unknown gzip compression method {}", h[2]);
        }
        let flags = h[3];
        if flags & 0xe0 != 0 {
            bail!("invalid gzip header (reserved flags set)");
        }
        let mut i = 10;
        if flags & 4 != 0 {
            if h.len() < i + 2 {
                return Err(truncated());
            }
            i += 2 + u16::from_le_bytes([h[i], h[i + 1]]) as usize;
        }
        for flag in [8, 16] {
            if flags & flag != 0 {
                match h.get(i..).and_then(|r| memchr::memchr(0, r)) {
                    Some(z) => i += z + 1,
                    None => return Err(truncated()),
                }
            }
        }
        if flags & 2 != 0 {
            i += 2;
        }
        if h.len() < i {
            return Err(truncated());
        }
        self.bits.seek_byte(b + i);
        Ok(true)
    }

    /// Reads the trailer after a member's last block: (CRC-32, length mod
    /// 2^32).
    pub(crate) fn trailer(&mut self) -> Result<(u32, u32)> {
        let d = self.bits.data;
        let b = self.bits.align();
        let Some(t) = d.get(b..b + 8) else {
            return Err(truncated());
        };
        self.bits.seek_byte(b + 8);
        Ok((
            u32::from_le_bytes(t[..4].try_into().unwrap()),
            u32::from_le_bytes(t[4..].try_into().unwrap()),
        ))
    }

    /// Decodes one block onto `out`, which may be copied from back to index
    /// `floor` (where the member's history starts); true if it was the
    /// member's last block.
    pub(crate) fn block<T: Sym>(&mut self, out: &mut Vec<T>, floor: usize) -> Result<bool> {
        self.bits.refill();
        let last = self.bits.take(1) == 1;
        match self.bits.take(2) {
            0 => self.stored(out)?,
            1 => {
                let f = fixed();
                decode(&mut self.bits, &f.lit, &f.dist, out, floor)?;
            }
            2 => {
                self.dynamic()?;
                decode(&mut self.bits, &self.lit, &self.dist, out, floor)?;
            }
            _ => bail!("invalid deflate block type (corrupt gzip input)"),
        }
        if self.bits.past_end() {
            return Err(truncated());
        }
        Ok(last)
    }

    fn stored<T: Sym>(&mut self, out: &mut Vec<T>) -> Result<()> {
        let d = self.bits.data;
        let b = self.bits.align();
        let Some(h) = d.get(b..b + 4) else {
            return Err(truncated());
        };
        let (len, nlen) = (
            u16::from_le_bytes([h[0], h[1]]),
            u16::from_le_bytes([h[2], h[3]]),
        );
        if len != !nlen {
            bail!("invalid stored block lengths (corrupt gzip input)");
        }
        let Some(raw) = d.get(b + 4..b + 4 + len as usize) else {
            return Err(truncated());
        };
        out.extend(raw.iter().map(|&x| T::lit(x)));
        self.bits.seek_byte(b + 4 + len as usize);
        Ok(())
    }

    /// Reads a dynamic block's code lengths and builds its tables.
    fn dynamic(&mut self) -> Result<()> {
        let b = &mut self.bits;
        b.refill();
        let nlit = b.take(5) as usize + 257;
        let ndist = b.take(5) as usize + 1;
        let npre = b.take(4) as usize + 4;
        if nlit > 286 || ndist > 30 {
            bail!("too many length or distance symbols (corrupt gzip input)");
        }
        let mut pl = [0u8; 19];
        b.refill();
        for (i, &o) in PRE_ORDER[..npre].iter().enumerate() {
            if i == 14 {
                b.refill();
            }
            pl[o] = b.take(3) as u8;
        }
        if !build(&mut self.pre, &pl, PRE_BITS, Code::Pre) {
            bail!("invalid code lengths set (corrupt gzip input)");
        }
        let total = nlit + ndist;
        let mut i = 0;
        while i < total {
            b.refill();
            let e = self.pre[(b.buf & ((1 << PRE_BITS) - 1)) as usize];
            if e & BAD != 0 {
                bail!("invalid code lengths set (corrupt gzip input)");
            }
            b.drop(e & LEN_MASK);
            let (fill, r) = match e >> 16 {
                l @ 0..=15 => {
                    self.lens[i] = l as u8;
                    i += 1;
                    continue;
                }
                16 if i == 0 => bail!("invalid bit length repeat (corrupt gzip input)"),
                16 => (self.lens[i - 1], 3 + b.take(2) as usize),
                17 => (0, 3 + b.take(3) as usize),
                _ => (0, 11 + b.take(7) as usize),
            };
            if i + r > total {
                bail!("invalid bit length repeat (corrupt gzip input)");
            }
            self.lens[i..i + r].fill(fill);
            i += r;
        }
        if b.past_end() {
            return Err(truncated());
        }
        if self.lens[256] == 0 {
            bail!("invalid code: missing end-of-block (corrupt gzip input)");
        }
        if !build(&mut self.lit, &self.lens[..nlit], LIT_BITS, Code::Lit) {
            bail!("invalid literal/lengths set (corrupt gzip input)");
        }
        if !build(
            &mut self.dist,
            &self.lens[nlit..total],
            DIST_BITS,
            Code::Dist,
        ) {
            bail!("invalid distances set (corrupt gzip input)");
        }
        Ok(())
    }

    /// Where to stop, if at all, before the block at the current bit: there
    /// if it is at or past `target` and [`Self::find`] would find it. (Other
    /// boundaries, such as before the empty fixed-code blocks pigz pads
    /// with, are passed, so that decoders stop where others start.)
    pub(crate) fn stop_at(&mut self, target: u64) -> Option<u64> {
        let here = self.bitpos();
        if here < target {
            return None;
        }
        let ok = self.probe(here);
        self.seek(here);
        ok.then_some(here)
    }

    /// The first bit in `from..to` where [`Self::probe`] says a block could
    /// start.
    pub(crate) fn find(&mut self, from: u64, to: u64) -> Option<u64> {
        let d = self.bits.data;
        let end = to.min(d.len().saturating_sub(16) as u64 * 8);
        let mut bit = from;
        while bit < end {
            // eight bit offsets per load
            let at = (bit / 8) as usize;
            let w = u128::from_le_bytes(d[at..at + 16].try_into().unwrap());
            for k in bit % 8..8 {
                let b = at as u64 * 8 + k;
                if b >= end {
                    return None;
                }
                let h = (w >> k) as u32;
                // BFINAL 0 and BTYPE dynamic (with sane counts) or stored
                let dynamic = h & 7 == 4 && (h >> 3) & 31 <= 29 && (h >> 8) & 31 <= 29;
                if (dynamic || h & 7 == 0) && self.probe(b) {
                    return Some(b);
                }
            }
            bit = (at as u64 + 1) * 8;
        }
        None
    }

    /// Whether a block that isn't a member's last could start at bit `bit`:
    /// a dynamic block whose code lengths are all valid, or a stored block
    /// with zero padding and matching lengths. It leaves the decoder
    /// anywhere.
    pub(crate) fn probe(&mut self, bit: u64) -> bool {
        let d = self.bits.data;
        let at = (bit / 8) as usize;
        if at + 16 > d.len() {
            return false;
        }
        let w = u128::from_le_bytes(d[at..at + 16].try_into().unwrap()) >> (bit % 8);
        match w & 7 {
            // BFINAL 0, BTYPE 2: the code-length code must be complete,
            // which few random bits are (checked before building anything)
            4 => {
                let npre = ((w >> 13) & 15) as usize + 4;
                ((w >> 3) & 31) <= 29
                    && ((w >> 8) & 31) <= 29
                    && {
                        let mut kraft = 0u32;
                        for i in 0..npre {
                            let l = ((w >> (17 + 3 * i)) & 7) as u32;
                            if l > 0 {
                                kraft += 128 >> l;
                            }
                        }
                        kraft == 128
                    }
                    && {
                        self.seek(bit + 3);
                        self.dynamic().is_ok()
                    }
            }
            // BFINAL 0, BTYPE 0: padding zero, LEN and NLEN complements
            0 => {
                let pad = (8 - (bit + 3) % 8) % 8;
                let b = (bit + 3).div_ceil(8) as usize;
                (w >> 3) & ((1 << pad) - 1) == 0 && {
                    let h = &d[b..b + 4];
                    let len = u16::from_le_bytes([h[0], h[1]]);
                    len == !u16::from_le_bytes([h[2], h[3]]) && b + 4 + len as usize <= d.len()
                }
            }
            _ => false,
        }
    }
}

/// Decodes a block's symbols onto `out` until its end-of-block code.
fn decode<T: Sym>(
    b: &mut Bits,
    lit: &[u32],
    dist: &[u32],
    out: &mut Vec<T>,
    floor: usize,
) -> Result<()> {
    // room for one more symbol: the longest copy and a word's overrun
    const MARGIN: usize = 258 + 16;
    let data = b.data;
    let (mut pos, mut buf, mut n) = (b.pos, b.buf, b.n);
    out.reserve(MARGIN + 4096);
    let mut len = out.len();
    let mut cap = out.capacity();
    let mut ptr = out.as_mut_ptr();
    let lmask = (1u64 << LIT_BITS) - 1;
    let dmask = (1u64 << DIST_BITS) - 1;
    // (so that look-ups in the first level need no bounds checks)
    assert!(lit.len() >= 1 << LIT_BITS && dist.len() >= 1 << DIST_BITS);
    let res = loop {
        if cap - len < MARGIN {
            // Safety: everything below `len` has been written
            unsafe { out.set_len(len) };
            out.reserve(len.max(1 << 16));
            cap = out.capacity();
            ptr = out.as_mut_ptr();
        }
        if pos + 8 <= data.len() {
            let w = u64::from_le_bytes(data[pos..pos + 8].try_into().unwrap());
            buf |= w << n;
            pos += ((63 - n) >> 3) as usize;
            n |= 56;
        } else {
            while n <= 56 {
                buf |= (data.get(pos).copied().unwrap_or(0) as u64) << n;
                pos += 1;
                n += 8;
            }
            if pos > data.len() + 16 {
                break Err(truncated());
            }
        }
        // a literal/length code (up to 15 bits), at least 56 bits in hand
        let mut e = lit[(buf & lmask) as usize];
        if e & SUB != 0 {
            buf >>= LIT_BITS;
            n -= LIT_BITS;
            e = lit[(e >> 16) as usize + (buf & ((1 << ((e >> 4) & 0xf)) - 1)) as usize];
        }
        let l = e & LEN_MASK;
        buf >>= l;
        n -= l;
        if e & LIT != 0 {
            // Safety: len + MARGIN <= cap
            unsafe { ptr.add(len).write(T::lit((e >> 16) as u8)) };
            len += 1;
            // two more literals of up to 11 bits fit in the bits in hand
            // (41 or more); anything else waits for the next round
            let e = lit[(buf & lmask) as usize];
            if e & LIT != 0 {
                let l = e & LEN_MASK;
                buf >>= l;
                n -= l;
                // Safety: as above (three symbols are within the margin)
                unsafe { ptr.add(len).write(T::lit((e >> 16) as u8)) };
                len += 1;
                let e = lit[(buf & lmask) as usize];
                if e & LIT != 0 {
                    let l = e & LEN_MASK;
                    buf >>= l;
                    n -= l;
                    // Safety: as above
                    unsafe { ptr.add(len).write(T::lit((e >> 16) as u8)) };
                    len += 1;
                }
            }
            continue;
        }
        if e & (EOB | BAD) != 0 {
            break if e & EOB != 0 {
                Ok(())
            } else {
                Err(anyhow::anyhow!(
                    "invalid literal/length code (corrupt gzip input)"
                ))
            };
        }
        // a length (up to 5 extra bits), a distance code (15) and its
        // extra bits (13): 48 bits at most, all in hand
        let x = (e >> 4) & 0xf;
        let length = (e >> 16) as usize + (buf & ((1u64 << x) - 1)) as usize;
        buf >>= x;
        n -= x;
        let mut d = dist[(buf & dmask) as usize];
        if d & SUB != 0 {
            buf >>= DIST_BITS;
            n -= DIST_BITS;
            d = dist[(d >> 16) as usize + (buf & ((1 << ((d >> 4) & 0xf)) - 1)) as usize];
        }
        if d & BAD != 0 {
            break Err(anyhow::anyhow!(
                "invalid distance code (corrupt gzip input)"
            ));
        }
        let l = d & LEN_MASK;
        buf >>= l;
        n -= l;
        let x = (d >> 4) & 0xf;
        let distance = (d >> 16) as usize + (buf & ((1u64 << x) - 1)) as usize;
        buf >>= x;
        n -= x;
        if distance > len - floor {
            break Err(anyhow::anyhow!(
                "invalid distance too far back (corrupt gzip input)"
            ));
        }
        // Safety: the source starts `distance` <= `len` symbols back and
        // the copy (with its overrun) ends within len + MARGIN <= cap
        unsafe { copy_match(ptr, len, distance, length) };
        len += length;
    };
    // Safety: everything below `len` has been written
    unsafe { out.set_len(len) };
    b.pos = pos;
    b.buf = buf;
    b.n = n;
    res
}

/// Copies `length` symbols from `dist` back to `ptr + at`, as LZ77 does
/// (overlapping copies repeat). May write up to 8 bytes past the end.
///
/// # Safety
/// `ptr[at - dist .. at]` is initialised and `ptr[at .. at + length + 8
/// bytes]` is writable.
#[inline(always)]
unsafe fn copy_match<T: Sym>(ptr: *mut T, at: usize, dist: usize, length: usize) {
    let dst = ptr.add(at);
    let src = dst.sub(dist);
    let size = std::mem::size_of::<T>();
    if dist * size >= 8 {
        // a word at a time: each word read lies wholly before the bytes
        // still to be written, so overlapping copies repeat correctly
        let (mut d8, mut s8) = (dst as *mut u8, src as *const u8);
        let end = dst.add(length) as *mut u8;
        loop {
            (d8 as *mut u64).write_unaligned((s8 as *const u64).read_unaligned());
            d8 = d8.add(8);
            s8 = s8.add(8);
            if d8 >= end {
                break;
            }
        }
    } else if size == 1 && dist == 1 {
        std::ptr::write_bytes(dst as *mut u8, *(src as *const u8), length);
    } else {
        for i in 0..length {
            dst.add(i).write(src.add(i).read());
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use std::io::Write;

    /// Decodes a whole gzip file, sequentially, as gzip does.
    pub(crate) fn gunzip(z: &[u8]) -> Result<Vec<u8>> {
        let mut inf = Inflater::new(z, 0);
        let mut out = Vec::new();
        while inf.member_header()? {
            let start = out.len();
            while !inf.block(&mut out, start)? {}
            let (crc, isize) = inf.trailer()?;
            if libdeflater::crc32(&out[start..]) != crc || (out.len() - start) as u32 != isize {
                bail!("crc");
            }
        }
        Ok(out)
    }

    fn gz(data: &[u8], level: u32) -> Vec<u8> {
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(level));
        e.write_all(data).unwrap();
        e.finish().unwrap()
    }

    /// Text that compresses like sequence: repeats near and far.
    pub(crate) fn sequence(n: usize, seed: u64) -> Vec<u8> {
        let mut s = seed | 1;
        let mut rnd = move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        let mut v = Vec::with_capacity(n + 300);
        while v.len() < n {
            match rnd() % 10 {
                0 if v.len() > 40_000 => {
                    let back = 1 + (rnd() % 40_000) as usize;
                    let k = (rnd() % 300) as usize;
                    let at = v.len() - back;
                    for i in 0..k {
                        let b = v[at + i];
                        v.push(b);
                    }
                }
                1 => v.extend(std::iter::repeat(b'N').take((rnd() % 2000) as usize)),
                2 => v.extend_from_slice(b"\n>seq\n"),
                _ => {
                    for _ in 0..60 {
                        v.push(b"ACGT"[(rnd() % 4) as usize]);
                    }
                    v.push(b'\n');
                }
            }
        }
        v.truncate(n);
        v
    }

    #[test]
    fn matches_flate2_at_every_level() {
        let data = sequence(3_000_000, 7);
        for level in [0, 1, 6, 9] {
            let z = gz(&data, level);
            assert!(gunzip(&z).unwrap() == data, "level {level}");
        }
        // binary, and tiny
        let bin: Vec<u8> = (0..200_000u32)
            .map(|i| (i.wrapping_mul(2654435761) >> 13) as u8)
            .collect();
        assert!(gunzip(&gz(&bin, 6)).unwrap() == bin);
        for n in [0, 1, 2, 3, 100] {
            assert_eq!(gunzip(&gz(&data[..n], 6)).unwrap(), &data[..n]);
        }
        // members end to end, and zero padding after them
        let mut two = gz(&data[..1000], 6);
        two.extend(gz(&data[1000..5000], 1));
        two.extend([0u8; 30]);
        assert_eq!(gunzip(&two).unwrap(), &data[..5000]);
    }

    #[test]
    fn corrupt_input_is_an_error_not_a_panic() {
        let data = sequence(300_000, 3);
        let z = gz(&data, 6);
        // cut anywhere
        for cut in (0..z.len()).step_by(997) {
            assert!(gunzip(&z[..cut]).is_err() || cut < 10, "cut {cut}");
        }
        // flipped bits: an error or (rarely) other output, never a panic
        let mut s = 99u64;
        for _ in 0..3000 {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let mut c = z.clone();
            let at = 10 + (s >> 33) as usize % (c.len() - 10);
            c[at] ^= 1 << (s >> 61);
            let _ = gunzip(&c);
        }
        // bytes after the last member that aren't one: Trailing, for the
        // caller to take as the end (never at the start of the input)
        let mut g = z.clone();
        g.extend_from_slice(b"garbage");
        let e = gunzip(&g).unwrap_err();
        assert_eq!(e.downcast_ref::<Trailing>().map(|t| t.0), Some(7));
        assert!(gunzip(b"garbage, not gzip")
            .unwrap_err()
            .downcast_ref::<Trailing>()
            .is_none());
    }

    #[test]
    fn markers_stand_for_the_unknown_window() {
        // decode a member from a later block with markers, then substitute
        let data = sequence(2_000_000, 11);
        let z = gz(&data, 6);
        let mut inf = Inflater::new(&z, 0);
        assert!(inf.member_header().unwrap());
        let mut out: Vec<u8> = Vec::new();
        let mut starts = vec![];
        loop {
            starts.push((inf.bitpos(), out.len()));
            if inf.block(&mut out, 0).unwrap() {
                break;
            }
        }
        assert!(starts.len() > 3, "{} blocks", starts.len());
        for &(bit, at) in &starts[1..] {
            // a non-final dynamic block is always accepted
            let head = (z[bit as usize / 8] as u32 | (z[bit as usize / 8 + 1] as u32) << 8)
                >> (bit % 8)
                & 7;
            let mut probe = Inflater::new(&z, 0);
            assert!(head != 4 || probe.probe(bit), "block at {bit}");
            let mut m: Vec<u16> = (0..WINDOW as u16).map(|i| 256 + i).collect();
            let mut inf = Inflater::new(&z, bit);
            while !inf.block(&mut m, 0).unwrap() {}
            let win = &data[at.saturating_sub(WINDOW)..at];
            let pad = WINDOW - win.len();
            let got: Vec<u8> = m[WINDOW..]
                .iter()
                .map(|&v| {
                    if v < 256 {
                        v as u8
                    } else {
                        win[v as usize - 256 - pad]
                    }
                })
                .collect();
            assert!(got == data[at..], "from bit {bit}");
        }
    }
}
