//! Likely coding segments from hexamer tables: a port of Richard Durbin's
//! [hexamer](https://github.com/richarddurbin/hexamer) (MIT; see
//! LICENSE-hexamer in mmft's repository), with its bugs fixed.
//!
//! A [`Table`] scores each of the 4,096 hexamers (pairs of adjacent
//! codons). [`Counts`] counts the hexamers of training sequences, coding
//! sequences in frame; [`Table::composition`] turns the counts into
//! hextable's scores, log2 of each hexamer's count over the mean count of
//! the hexamers with the same base composition, so that composition alone
//! carries no signal; [`Table::ratio`] gives log-likelihood ratios against
//! the counts of background sequence instead. A hexamer with a stop codon
//! scores -100. [`Table::read`] and [`Table::parse`] read a table file
//! (from `mmft hextable` or Durbin's `hextable -o`), and [`Table::text`]
//! is the file.
//!
//! A [`Scanner`] adds a table's scores up along each of the six frames of
//! a sequence (one hexamer per codon) and returns every maximal-scoring
//! segment over a threshold as a [`Segment`]: a stretch no extension or
//! trimming of which scores higher, found exactly (Ruzzo and Tompa's
//! algorithm) from the table's values in millionths of a bit, so that the
//! same input gives the same segments on any machine. Bases other than
//! A, C, G and T/U end segments. These are the segments `mmft hexamer`
//! writes (without `--classic`), and [`Options::best`] is its `--best`.
//! mmft's `docs/hexamer.md` explains the method and how to choose the
//! threshold, with an evaluation on *C. elegans*.
//!
//! Coordinates are 0-based and half-open on the forward strand, whichever
//! strand a segment is on.
//!
//! ```
//! use mmft::hexamer::{Counts, Options, Scanner, Table};
//!
//! // train on coding sequences in frame (normally a few hundred genes)
//! let cds: [&[u8]; 2] = [
//!     b"ATGGCTGAAGATCTGAAAGCTGAAGATCTGAAAGCTGAAGATCTGAAAGCTGAAGATCTGTAA",
//!     b"ATGAAAGCTGAAGATCTGGCTGAAAAAGATCTGGCTGAAAAAGATCTGGCTGAAAAACTGTGA",
//! ];
//! let mut counts = Counts::in_frame();
//! for s in cds {
//!     counts.add(s);
//! }
//! let (table, _stats) = Table::composition(&counts, Some(1))?; // stops of NCBI code 1
//!
//! // segments over 10 bits in a sequence holding the first CDS, after
//! // bases that end in a stop codon in its frame
//! let scanner = Scanner::new(table, Options { threshold: 10.0, ..Options::default() })?;
//! let mut seq = b"TTACCGTTTAA".to_vec();
//! seq.extend_from_slice(cds[0]);
//! let segs = scanner.segments(&seq);
//! let best = segs.iter().max_by(|a, b| a.bits.total_cmp(&b.bits)).unwrap();
//! // on the forward strand, in the CDS's frame, within the CDS (11..74)
//! assert!(!best.reverse && best.frame == 11 % 3);
//! assert!(best.start >= 11 && best.end <= 74);
//! # Ok::<(), anyhow::Error>(())
//! ```

use crate::seq;
use crate::translate::TABLES;
use anyhow::{bail, Context, Result};
use std::collections::BTreeMap;
use std::io::Write;
use std::path::Path;

/// Number of hexamers: 4^6.
pub(crate) const NHEX: usize = 4096;
/// A base other than A, C, G, T/U.
pub(crate) const BAD: u8 = 4;
/// The score of a hexamer with a stop codon.
pub(crate) const STOP: f32 = -100.0;
/// Millionths of a bit per bit.
pub(crate) const MICRO: f64 = 1e6;

/// A, C, G, T/U in either case -> 0..3 (hexamer's codes); anything else BAD.
pub(crate) static CODE: [u8; 256] = {
    let mut t = [BAD; 256];
    let p: [(u8, u8); 5] = [(b'A', 0), (b'C', 1), (b'G', 2), (b'T', 3), (b'U', 3)];
    let mut i = 0;
    while i < p.len() {
        t[p[i].0 as usize] = p[i].1;
        t[(p[i].0 + 32) as usize] = p[i].1;
        i += 1;
    }
    t
};

/// The codes of a raw sequence's bases (line breaks and spaces dropped).
pub(crate) fn codes_of(raw: &[u8], out: &mut Vec<u8>) {
    out.clear();
    seq::strip_non_bases(raw, out);
    for b in out.iter_mut() {
        *b = CODE[*b as usize];
    }
}

// ---------------------------------------------------------------- tables

/// Which codons (hexamer's order: index a*16 + c*4 + g with A=0 C=1 G=2
/// T=3) are stops in NCBI genetic code `id`.
pub(crate) fn stop_codons(id: u8) -> Result<[bool; 64]> {
    let Some(&(_, _, aas)) = TABLES.iter().find(|t| t.0 == id) else {
        let ids: Vec<String> = TABLES.iter().map(|t| t.0.to_string()).collect();
        bail!("unknown genetic code {id}; available: {}", ids.join(", "));
    };
    // TABLES are in TCAG order
    const TCAG: [usize; 4] = [2, 1, 3, 0];
    let mut stops = [false; 64];
    for (i, s) in stops.iter_mut().enumerate() {
        let (a, b, c) = (TCAG[i >> 4], TCAG[(i >> 2) & 3], TCAG[i & 3]);
        *s = aas[a * 16 + b * 4 + c] == b'*';
    }
    Ok(stops)
}

/// Hexamer counts of a set of training sequences, for [`Table::composition`]
/// and [`Table::ratio`] (hextable's counting).
///
/// Every hexamer starts from a count of 1, so that none scores minus
/// infinity. A hexamer with a base other than A, C, G or T/U is left out
/// ([`Counts::skipped`]).
///
/// ```
/// let mut c = mmft::hexamer::Counts::in_frame();
/// c.add(b"ATGAAACCCTAA"); // ATGAAA and AAACCC; the stop codon is left out
/// c.add(b"ATGNAACCCTTT");
/// assert_eq!((c.sequences(), c.hexamers(), c.skipped()), (2, 2, 2));
/// ```
#[derive(Clone, Debug)]
pub struct Counts {
    pub(crate) hex: Vec<u64>,
    /// counts, prior included (hextable's nHex)
    pub(crate) total: u64,
    /// first codon of each counted hexamer
    pub(crate) codon: [u64; 64],
    pub(crate) seqs: u64,
    /// hexamers counted (prior not included)
    pub(crate) counted: u64,
    /// hexamers left out for a base other than ACGT
    pub(crate) skipped: u64,
    /// every position (hextable -n), not codon steps
    pub(crate) every: bool,
    buf: Vec<u8>,
}

impl Counts {
    fn new(every: bool) -> Counts {
        Counts {
            hex: vec![1; NHEX],
            total: NHEX as u64,
            codon: [0; 64],
            seqs: 0,
            counted: 0,
            skipped: 0,
            every,
            buf: Vec::new(),
        }
    }

    /// Counts for coding sequences in frame (hextable's default): codons
    /// 1-2, 2-3, ... of each sequence from its first base, the last codon
    /// (the stop) left out.
    pub fn in_frame() -> Counts {
        Counts::new(false)
    }

    /// Counts of the hexamers at every position (`mmft hextable -n`), for a
    /// table of non-coding sequence that a [`Scanner`] with
    /// [`Options::every_position`] uses.
    ///
    /// ```
    /// let mut c = mmft::hexamer::Counts::every_position();
    /// c.add(b"ATGAAAC");
    /// assert_eq!(c.hexamers(), 2); // ATGAAA and TGAAAC
    /// ```
    pub fn every_position() -> Counts {
        Counts::new(true)
    }

    /// Counts the hexamers of one sequence. `bases` is the sequence, as
    /// [`Record::bases`](crate::Record::bases) gives it (line breaks and
    /// spaces are skipped), in either case; U counts as T.
    pub fn add(&mut self, bases: &[u8]) {
        let mut buf = std::mem::take(&mut self.buf);
        codes_of(bases, &mut buf);
        self.add_codes(&buf);
        self.buf = buf;
    }

    /// Counts one sequence's hexamers from its codes ([`codes_of`]).
    pub(crate) fn add_codes(&mut self, codes: &[u8]) {
        self.seqs += 1;
        each_training_hexamer(codes, self.every, |h| match h {
            Some(i) => {
                self.hex[i] += 1;
                self.total += 1;
                self.codon[i >> 6] += 1;
                self.counted += 1;
            }
            None => self.skipped += 1,
        });
    }

    /// The number of sequences added.
    pub fn sequences(&self) -> u64 {
        self.seqs
    }

    /// The number of hexamers counted (the starting count of 1 each not
    /// included).
    pub fn hexamers(&self) -> u64 {
        self.counted
    }

    /// The number of hexamers left out for a base other than A, C, G or T/U.
    pub fn skipped(&self) -> u64 {
        self.skipped
    }
}

/// The hexamers hextable counts in a sequence: in frame, codons 1-2, 2-3,
/// ..., leaving out the last codon (hextable's `i < len-3`); with
/// `noncoding`, every hexamer. `None` for one with a base other than ACGT.
pub(crate) fn each_training_hexamer(c: &[u8], noncoding: bool, mut f: impl FnMut(Option<usize>)) {
    let step = if noncoding { 1 } else { 3 };
    let more = |p: usize| match noncoding {
        true => p + 6 <= c.len(),
        // hextable's `i < len-3` for the second codon at i = p + 3
        false => p + 6 < c.len(),
    };
    let mut p = 0;
    while more(p) {
        let w = &c[p..p + 6];
        if w.contains(&BAD) {
            f(None);
        } else {
            f(Some(w.iter().fold(0, |i, &b| (i << 2) | b as usize)));
        }
        p += step;
    }
}

/// hextable's composition key: A adds 1111, C 1110, G 1100, T 1000 (its
/// `switch` falls through), one-to-one with base composition.
fn comp_key(mut i: usize) -> usize {
    let mut k = 0;
    for _ in 0..6 {
        k += [1111, 1110, 1100, 1000][i & 3];
        i >>= 2;
    }
    k
}

/// What a trained table says about its training data, as `mmft hextable`
/// reports it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TableStats {
    /// The expected score per codon of the training sequences, in bits:
    /// how well the table tells them from the alternative.
    pub coding: f64,
    /// The expected score per codon of the alternative: shuffled training
    /// sequences ([`Table::composition`], with stop codons left out) or the
    /// background ([`Table::ratio`]).
    pub other: f64,
    /// The lowest score other than those of stop codons (at most 0).
    pub min: f32,
    /// The highest score (at least 0).
    pub max: f32,
    /// The number of hexamers holding a stop codon, which score -100.
    pub stops: usize,
}

fn is_stop(i: usize, stops: Option<&[bool; 64]>) -> bool {
    stops.is_some_and(|s| s[i & 63] || s[i >> 6])
}

/// hextable's composition-normalised table, in its arithmetic (single
/// precision, its order of sums), so that tables match it to the byte.
pub(crate) fn composition_table(c: &Counts, stops: Option<&[bool; 64]>) -> (Vec<f32>, TableStats) {
    let mut sum = vec![0f32; 10_000];
    let mut n = vec![0u32; 10_000];
    for (i, &h) in c.hex.iter().enumerate() {
        let k = comp_key(i);
        sum[k] += h as f32;
        n[k] += 1;
    }
    for k in 0..sum.len() {
        if n[k] > 0 {
            sum[k] /= n[k] as f32;
        }
    }
    let mut tab = vec![0f32; NHEX];
    let mut st = TableStats {
        coding: 0.0,
        other: 0.0,
        min: 0.0,
        max: 0.0,
        stops: 0,
    };
    for i in 0..NHEX {
        if is_stop(i, stops) {
            tab[i] = STOP;
            st.stops += 1;
            continue;
        }
        let k = comp_key(i);
        let x = c.hex[i] as f32 / sum[k];
        tab[i] = log2(x);
        st.other += tab[i] as f64 * sum[k] as f64 / c.total as f64;
        st.coding += tab[i] as f64 * c.hex[i] as f64 / c.total as f64;
        st.min = st.min.min(tab[i]);
        st.max = st.max.max(tab[i]);
    }
    (tab, st)
}

/// hextable -2: log2 of each hexamer's frequency in `c` over that in `bg`.
pub(crate) fn ratio_table(
    c: &Counts,
    bg: &Counts,
    stops: Option<&[bool; 64]>,
) -> (Vec<f32>, TableStats) {
    let rat = bg.total as f32 / c.total as f32;
    let mut tab = vec![0f32; NHEX];
    let mut st = TableStats {
        coding: 0.0,
        other: 0.0,
        min: 0.0,
        max: 0.0,
        stops: 0,
    };
    for i in 0..NHEX {
        if is_stop(i, stops) {
            tab[i] = STOP;
            st.stops += 1;
            continue;
        }
        let x = rat * c.hex[i] as f32 / bg.hex[i] as f32;
        tab[i] = log2(x);
        st.coding += tab[i] as f64 * c.hex[i] as f64 / c.total as f64;
        st.other += tab[i] as f64 * bg.hex[i] as f64 / bg.total as f64;
        st.min = st.min.min(tab[i]);
        st.max = st.max.max(tab[i]);
    }
    (tab, st)
}

/// `log(x) / log(2.0)` as hextable computes it: in double, stored as float.
fn log2(x: f32) -> f32 {
    ((x as f64).ln() / std::f64::consts::LN_2) as f32
}

/// A table as hextable -o writes it: 16 per line, " %7.3f" (" %7.1f" for
/// scores at or below -10).
pub(crate) fn format_table(tab: &[f32]) -> Vec<u8> {
    let mut t = Vec::with_capacity(NHEX * 8 + 256);
    for row in tab.chunks(16) {
        for &v in row {
            if v > -10.0 {
                let _ = write!(t, " {v:7.3}");
            } else {
                let _ = write!(t, " {v:7.1}");
            }
        }
        t.push(b'\n');
    }
    t
}

/// A hexamer table: a score in bits for each of the 4,096 hexamers.
///
/// Make one from training counts ([`Table::composition`],
/// [`Table::ratio`]) or read one from a file ([`Table::read`],
/// [`Table::parse`]). Either way the table is what its file says: the
/// scores are those of the file's text, three decimals, so that a table
/// trained here and one written and read back scan alike.
///
/// Hexamer `i` is bases `b0..b5` with `i = b0*1024 + b1*256 + ... + b5` and
/// A = 0, C = 1, G = 2, T = 3 (Durbin's order), so `AAAAAA` is 0 and
/// `TTTTTT` is 4,095.
#[derive(Clone, Debug)]
pub struct Table {
    /// as hexamer reads the file (single precision)
    pub(crate) f32: Vec<f32>,
    /// exactly as written, in millionths of a bit (hextable writes three
    /// decimals), so that segments are summed and compared exactly
    pub(crate) micro: Vec<i64>,
    /// the file, as hextable -o writes it
    pub(crate) text: Vec<u8>,
}

impl Table {
    /// hextable's composition-normalised table: each hexamer scores log2 of
    /// its count over the mean count of the hexamers with the same base
    /// composition. With `stops` set to an NCBI genetic code (1 is the
    /// standard code), a hexamer holding one of its stop codons scores
    /// -100; `None` gives no stop penalty, as for counts of
    /// [`Counts::every_position`] (`mmft hextable -n`).
    ///
    /// The scores are computed as Durbin's hextable computes them, so the
    /// [`Table::text`] is byte for byte the file it writes from the same
    /// sequences.
    ///
    /// # Errors
    ///
    /// When `stops` is not an NCBI genetic code, or `counts` holds no
    /// hexamers.
    ///
    /// # Examples
    ///
    /// ```
    /// use mmft::hexamer::{Counts, Table};
    ///
    /// let mut counts = Counts::in_frame();
    /// counts.add(b"ATGGCTGAAGATCTGAAAGCTGAAGATCTGTAA");
    /// let (table, stats) = Table::composition(&counts, Some(1))?;
    /// assert_eq!(stats.stops, 375); // 4,096 - 61 x 61 hexamers hold TAA, TAG or TGA
    /// assert_eq!(table.scores()[0b11_00_00_00_00_00], -100.0); // TAAAAA
    /// assert!(stats.coding > 0.0);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn composition(counts: &Counts, stops: Option<u8>) -> Result<(Table, TableStats)> {
        let stops = stops.map(stop_codons).transpose()?;
        if counts.counted == 0 {
            bail!("no hexamers counted: the training sequences need at least 3 codons each");
        }
        let (tab, st) = composition_table(counts, stops.as_ref());
        Ok((Table::from_scores(&tab), st))
    }

    /// hextable `-2`'s log-likelihood table: each hexamer scores log2 of its
    /// frequency in `counts` over its frequency in `background` (non-coding
    /// sequence such as introns, say). `stops` is as for
    /// [`Table::composition`].
    ///
    /// # Errors
    ///
    /// When `stops` is not an NCBI genetic code, either set of counts holds
    /// no hexamers, or the two were counted differently (one
    /// [`Counts::in_frame`], the other [`Counts::every_position`]).
    ///
    /// # Examples
    ///
    /// ```
    /// use mmft::hexamer::{Counts, Table};
    ///
    /// let (mut coding, mut introns) = (Counts::in_frame(), Counts::in_frame());
    /// coding.add(b"ATGGCTGAAGATCTGAAAGCTGAAGATCTGTAA");
    /// introns.add(b"GTAAGTTTTTATTTTATTTCAGTTTTATTTTAG");
    /// let (table, stats) = Table::ratio(&coding, &introns, Some(1))?;
    /// assert!(stats.coding > stats.other);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn ratio(
        counts: &Counts,
        background: &Counts,
        stops: Option<u8>,
    ) -> Result<(Table, TableStats)> {
        let stops = stops.map(stop_codons).transpose()?;
        if counts.every != background.every {
            bail!("the training and background hexamers were counted differently (in frame and at every position)");
        }
        if counts.counted == 0 {
            bail!("no hexamers counted: the training sequences need at least 3 codons each");
        }
        if background.counted == 0 {
            bail!("no hexamers counted in the background sequences");
        }
        let (tab, st) = ratio_table(counts, background, stops.as_ref());
        Ok((Table::from_scores(&tab), st))
    }

    /// The table hextable writes for scores `tab`, read back.
    fn from_scores(tab: &[f32]) -> Table {
        let text = format_table(tab);
        let t = std::str::from_utf8(&text).expect("a table is ASCII");
        let mut table = parse_table(t, "table").expect("hextable's own text parses");
        table.text = text;
        table
    }

    /// Reads a table file: 4,096 numbers separated by white space, as
    /// `mmft hextable` and Durbin's `hextable -o` write them.
    ///
    /// # Errors
    ///
    /// When the file can't be read, an entry is not a number, or there are
    /// not exactly 4,096 numbers; the message names the file and the entry.
    ///
    /// # Examples
    ///
    /// ```
    /// # let dir = std::env::temp_dir().join(format!("mmft-doc-hex-{}", std::process::id()));
    /// # std::fs::create_dir_all(&dir)?;
    /// let path = dir.join("flat.hex");
    /// std::fs::write(&path, "0.5 ".repeat(4096))?;
    /// let table = mmft::hexamer::Table::read(&path)?;
    /// assert!(table.scores().iter().all(|&s| s == 0.5));
    /// # std::fs::remove_dir_all(&dir)?;
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn read(path: impl AsRef<Path>) -> Result<Table> {
        let path = path.as_ref();
        let text = std::fs::read_to_string(path)
            .with_context(|| format!("can't read the table {}", path.display()))?;
        parse_table(&text, &path.display().to_string())
    }

    /// Parses the text of a table file (see [`Table::read`]).
    ///
    /// # Errors
    ///
    /// When an entry is not a number, or there are not exactly 4,096.
    ///
    /// # Examples
    ///
    /// ```
    /// let table = mmft::hexamer::Table::parse(&"-1 ".repeat(4096))?;
    /// assert_eq!(table.scores().len(), 4096);
    /// let err = mmft::hexamer::Table::parse("1 2 3").unwrap_err();
    /// assert!(err.to_string().contains("has 3 numbers"));
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn parse(text: &str) -> Result<Table> {
        parse_table(text, "table")
    }

    /// The table file: 4,096 numbers, 16 per line, as hextable `-o` writes
    /// them (three decimals; one for -10 and below). For a table read from
    /// a file, the same scores written in that layout.
    ///
    /// ```
    /// let table = mmft::hexamer::Table::parse(&"0.25 ".repeat(4096))?;
    /// assert!(table.text().starts_with(b"   0.250   0.250"));
    /// assert_eq!(table.text().iter().filter(|&&b| b == b'\n').count(), 256);
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn text(&self) -> &[u8] {
        &self.text
    }

    /// The 4,096 scores in bits, indexed as the type's docs say, in single
    /// precision as Durbin's hexamer reads them (a [`Scanner`] adds up the
    /// scores of the text exactly instead).
    pub fn scores(&self) -> &[f32] {
        &self.f32
    }
}

fn parse_table(text: &str, name: &str) -> Result<Table> {
    let mut t = Table {
        f32: Vec::with_capacity(NHEX),
        micro: Vec::with_capacity(NHEX),
        text: Vec::new(),
    };
    let mut n = 0;
    for w in text.split_ascii_whitespace() {
        n += 1;
        if n > NHEX {
            continue;
        }
        let (Ok(a), Ok(b)) = (w.parse::<f32>(), w.parse::<f64>()) else {
            bail!(
                "{name}: entry {n} is '{w}', not a number; a hexamer table is 4,096 numbers \
                 (from hextable)"
            );
        };
        if !b.is_finite() || b.abs() >= 1e9 {
            bail!("{name}: entry {n} is '{w}', not a hexamer score");
        }
        t.f32.push(a);
        t.micro.push((b * MICRO).round() as i64);
    }
    if n != NHEX {
        bail!("{name} has {n} numbers; a hexamer table has 4,096, one per hexamer (from hextable)");
    }
    t.text = format_table(&t.f32);
    Ok(t)
}

// ------------------------------------------------------------ scanning

/// Calls `f(m, index, clean)` for each hexamer of one frame of `codes`:
/// those starting at `off`, `off + step`, ... of the forward strand, or
/// with `REV` of the reverse complement; `clean` is false for one with a
/// base other than ACGT (whose index then treats that base as A + its
/// low bits).
#[inline]
fn scan_frame<const REV: bool>(
    codes: &[u8],
    step: usize,
    off: usize,
    mut f: impl FnMut(usize, usize, bool),
) {
    let n = codes.len();
    if n < off + 6 {
        return;
    }
    let get = |q: usize| -> u8 {
        if REV {
            let c = codes[n - 1 - q];
            if c < BAD {
                3 - c
            } else {
                c
            }
        } else {
            codes[q]
        }
    };
    // the window starting at p is clean if p >= clean_from
    let mut clean_from = 0;
    let mut idx = 0usize;
    for q in off..off + 6 {
        let c = get(q);
        if c >= BAD {
            clean_from = q + 1;
        }
        idx = ((idx << 2) | (c & 3) as usize) & 0xfff;
    }
    let (mut p, mut m) = (off, 0);
    loop {
        f(m, idx, p >= clean_from);
        let next = p + step;
        if next + 6 > n {
            break;
        }
        for q in p + 6..next + 6 {
            let c = get(q);
            if c >= BAD {
                clean_from = q + 1;
            }
            idx = ((idx << 2) | (c & 3) as usize) & 0xfff;
        }
        p = next;
        m += 1;
    }
}

const NONE: usize = usize::MAX;

/// A candidate segment of Ruzzo and Tompa's algorithm: elements `a..=b`,
/// the running sum before `a` (`l`) and through `b` (`r`), and the nearest
/// earlier candidate with a smaller `l` (to skip to when searching).
struct Cand {
    a: usize,
    b: usize,
    l: i64,
    r: i64,
    lower: usize,
}

/// All maximal-scoring segments of a stream of scores (Ruzzo and Tompa,
/// 1999), in linear time, keeping those scoring over a threshold. Scores
/// are integers (millionths of a bit), so sums and ties are exact.
/// `flush` between two scores ends every segment (as a score of minus
/// infinity would).
struct Exact {
    st: Vec<Cand>,
    cum: i64,
    thresh: i64,
    /// segments found: (first, last element, score), in order
    out: Vec<(usize, usize, i64)>,
}

impl Exact {
    fn new(thresh: i64) -> Exact {
        Exact {
            st: Vec::new(),
            cum: 0,
            thresh,
            out: Vec::new(),
        }
    }

    fn push(&mut self, m: usize, v: i64) {
        if self.st.is_empty() {
            self.cum = 0;
        }
        let l = self.cum;
        self.cum += v;
        // a segment never starts or ends with a score <= 0
        if v <= 0 {
            return;
        }
        let mut c = Cand {
            a: m,
            b: m,
            l,
            r: self.cum,
            lower: NONE,
        };
        loop {
            // the last candidate whose l is below c's
            let mut j = self.st.len().wrapping_sub(1);
            while j != NONE && self.st[j].l >= c.l {
                j = self.st[j].lower;
            }
            if j == NONE {
                // every candidate so far is final: a later segment can't
                // reach past this one, whose l is below theirs
                self.flush();
                let base = c.l;
                c.l = 0;
                c.r -= base;
                self.cum -= base;
                self.st.push(c);
                return;
            }
            if self.st[j].r >= c.r {
                c.lower = j;
                self.st.push(c);
                return;
            }
            // c extends candidate j: merge, and look again
            c = Cand {
                a: self.st[j].a,
                b: c.b,
                l: self.st[j].l,
                r: c.r,
                lower: NONE,
            };
            self.st.truncate(j);
        }
    }

    fn flush(&mut self) {
        for c in self.st.drain(..) {
            let s = c.r - c.l;
            if s > self.thresh {
                self.out.push((c.a, c.b, s));
            }
        }
    }
}

/// A run of hexamer's prefix sums from one running minimum to the next:
/// where it starts (and its sum there), and its largest sum, at its last
/// position if repeated.
struct Run {
    start: usize,
    low: f32,
    high: f32,
    at: usize,
}

/// hexamer's segments of one frame from its running sums `push`ed in
/// order: those of `processPartial`, without its arrays. A segment starts
/// at a running minimum i (`mins[k] == i`) and ends at the last maximum of
/// all the sums from i on (`maxes[i]`), when that falls before the next
/// running minimum, i.e. when the run's largest sum beats every later sum.
struct Classic {
    runs: Vec<Run>,
    sum: f32,
    m: usize,
}

impl Classic {
    fn new() -> Classic {
        Classic {
            runs: Vec::new(),
            sum: 0.0,
            m: 0,
        }
    }

    /// The next hexamer's score: hexamer's `score += tab[index]`.
    fn push(&mut self, v: f32) {
        self.sum += v;
        let p = self.sum;
        match self.runs.last_mut() {
            Some(r) if p >= r.low => {
                if p >= r.high {
                    r.high = p;
                    r.at = self.m;
                }
            }
            _ => self.runs.push(Run {
                start: self.m,
                low: p,
                high: p,
                at: self.m,
            }),
        }
        self.m += 1;
    }

    /// (start, end, score) of the segments over `thresh`, in order, as
    /// positions in the frame's sums.
    fn segments(&self, thresh: f32) -> Vec<(usize, usize, f32)> {
        let mut best = f32::NEG_INFINITY;
        let mut segs = Vec::new();
        for r in self.runs.iter().rev() {
            if r.high > best {
                let s = r.high - r.low;
                if s > thresh {
                    segs.push((r.start, r.at, s));
                }
                best = r.high;
            }
        }
        segs.reverse();
        segs
    }
}

/// A segment as the command reports it: 1-based inclusive on the forward
/// strand.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Seg {
    pub(crate) start: usize,
    pub(crate) end: usize,
    pub(crate) score: Score,
    pub(crate) reverse: bool,
}

/// A segment's score: hexamer's single-precision sum (--classic), or the
/// exact sum in millionths of a bit.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Score {
    Single(f32),
    Micro(i64),
}

impl std::fmt::Display for Score {
    /// As printf's `%.4f`: four decimals, ties to even (exactly, for
    /// `Micro`)
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match *self {
            Score::Single(s) => write!(f, "{s:.4}"),
            Score::Micro(v) => {
                let a = v.unsigned_abs();
                let (q, r) = (a / 100, a % 100);
                let q = if r > 50 || (r == 50 && q % 2 == 1) {
                    q + 1
                } else {
                    q
                };
                let sign = if v < 0 { "-" } else { "" };
                write!(f, "{sign}{}.{:04}", q / 10_000, q % 10_000)
            }
        }
    }
}

impl Score {
    pub(crate) fn key(&self) -> i64 {
        match *self {
            Score::Single(s) => (s as f64 * MICRO) as i64,
            Score::Micro(v) => v,
        }
    }
}

/// How a [`Scanner`] scans. The defaults are `mmft hexamer`'s: segments
/// over 20 bits, in codon steps, every maximal segment.
///
/// ```
/// let opts = mmft::hexamer::Options { threshold: 40.0, best: true, ..Default::default() };
/// assert!(!opts.every_position);
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    /// Keep segments scoring more than this many bits (default 20). On
    /// *C. elegans* chromosome V, 20 bits found 83% of the coding bases,
    /// and 40 bits 53%, two-thirds of what it covered being coding.
    pub threshold: f64,
    /// Score every position rather than codon steps, with phase undefined
    /// (`mmft hexamer -n`), for a table of [`Counts::every_position`].
    pub every_position: bool,
    /// Keep only the best of overlapping segments (`mmft hexamer --best`):
    /// from the highest score down (ties by position), a segment is dropped
    /// if one already kept shares at least half of the shorter of the two,
    /// on either strand and in any frame. Use it to call the strand and
    /// frame of coding regions, or to count them.
    pub best: bool,
}

impl Default for Options {
    fn default() -> Options {
        Options {
            threshold: 20.0,
            every_position: false,
            best: false,
        }
    }
}

/// A likely coding segment, found by [`Scanner::segments`].
///
/// The coordinates are 0-based and half-open on the forward strand, on
/// either strand: `bases[start..end]`. On its own strand a segment starts
/// at the first base of a codon (a hexamer) and is a whole number of codons
/// long, at least two. As GFF3, it is `start + 1` to `end`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Segment {
    /// First base, 0-based, on the forward strand.
    pub start: usize,
    /// One past the last base, on the forward strand.
    pub end: usize,
    /// On the reverse strand.
    pub reverse: bool,
    /// The frame: where the segment's codons start on its strand, counted
    /// from the strand's first base, modulo 3 (0, 1 or 2). On the forward
    /// strand it is `start % 3`; on the reverse strand `(len - end) % 3`
    /// for a sequence of `len` bases. Always 0 with
    /// [`Options::every_position`].
    pub frame: u8,
    /// The segment's score: its hexamers' scores added up, in bits (exactly,
    /// from the table's three decimals).
    pub bits: f64,
}

/// Finds the likely coding segments of sequences with a hexamer table.
///
/// Build one with [`Scanner::new`], then call [`Scanner::segments`] on each
/// sequence. A `Scanner` is `Send` and `Sync`, so threads can share one.
/// Scanning is linear in the sequence's length, one pass per frame, and
/// keeps a byte per base while it works.
#[derive(Clone, Debug)]
pub struct Scanner {
    pub(crate) tab: Table,
    pub(crate) step: usize,
    /// hexamer's threshold (--classic), and in millionths of a bit
    pub(crate) thresh: f64,
    pub(crate) thresh_micro: i64,
    /// Durbin's hexamer's segments, sums and coordinates (--classic)
    pub(crate) classic: bool,
    /// keep only the best of overlapping segments
    pub(crate) best: bool,
}

/// The frames of a sequence in hexamer's order: forward offsets, then
/// reverse.
fn frame_of(k: usize, step: usize) -> (bool, usize) {
    (k >= step, k % step)
}

impl Scanner {
    /// A scanner for `table`, as `opts` says.
    ///
    /// # Errors
    ///
    /// When [`Options::threshold`] is not a finite number.
    ///
    /// # Examples
    ///
    /// ```
    /// use mmft::hexamer::{Options, Scanner, Table};
    ///
    /// let table = Table::parse(&"1 ".repeat(4096))?;
    /// let scanner = Scanner::new(table.clone(), Options::default())?;
    /// let nan = Options { threshold: f64::NAN, ..Options::default() };
    /// assert!(Scanner::new(table, nan).is_err());
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn new(table: Table, opts: Options) -> Result<Scanner> {
        if !opts.threshold.is_finite() {
            bail!("the threshold must be a number of bits");
        }
        Ok(Scanner {
            tab: table,
            step: if opts.every_position { 1 } else { 3 },
            thresh: opts.threshold,
            thresh_micro: (opts.threshold * MICRO).round() as i64,
            classic: false,
            best: opts.best,
        })
    }

    /// The likely coding segments of one sequence, on both strands and in
    /// all frames, sorted by start, then end, then strand (forward first),
    /// then score.
    ///
    /// `bases` is the sequence, as [`Record::bases`](crate::Record::bases)
    /// gives it (line breaks and spaces are skipped), in either case; U
    /// counts as T. A base other than A, C, G or T/U ends a segment.
    ///
    /// # Examples
    ///
    /// ```
    /// use mmft::hexamer::{Options, Scanner, Table};
    ///
    /// // every hexamer scores 1 bit: in each frame, one segment from end to end
    /// let table = Table::parse(&"1 ".repeat(4096))?;
    /// let scanner = Scanner::new(table, Options { threshold: 2.0, ..Options::default() })?;
    /// let segs = scanner.segments(b"ACGTACGTACGTAC"); // 14 bases: 3 hexamers per frame
    /// assert_eq!(segs.len(), 6);
    /// let s = segs[0]; // frame 0 of the forward strand: hexamers at 0, 3 and 6
    /// assert_eq!((s.start, s.end, s.reverse, s.frame, s.bits), (0, 12, false, 0, 3.0));
    /// # Ok::<(), anyhow::Error>(())
    /// ```
    pub fn segments(&self, bases: &[u8]) -> Vec<Segment> {
        let mut codes = Vec::with_capacity(bases.len());
        codes_of(bases, &mut codes);
        let n = codes.len();
        let mut segs = Vec::new();
        for k in 0..self.frames() {
            self.frame(&codes, k, &mut segs);
        }
        if self.best {
            best_only(&mut segs);
        }
        sort_segs(&mut segs);
        let step = self.step;
        segs.iter()
            .map(|s| Segment {
                start: s.start - 1,
                end: s.end,
                reverse: s.reverse,
                frame: if s.reverse {
                    (n - s.end) % step
                } else {
                    (s.start - 1) % step
                } as u8,
                bits: s.score.key() as f64 / MICRO,
            })
            .collect()
    }

    /// The table it scans with.
    pub fn table(&self) -> &Table {
        &self.tab
    }

    /// The number of frames: 6, or 2 scoring every position.
    pub(crate) fn frames(&self) -> usize {
        2 * self.step
    }

    /// The segments of frame `k` of a sequence's codes; for --classic also
    /// hexamer's total of their lengths.
    pub(crate) fn frame(&self, codes: &[u8], k: usize, out: &mut Vec<Seg>) -> u64 {
        let (rev, off) = frame_of(k, self.step);
        if rev {
            self.frame_on::<true>(codes, off, out)
        } else {
            self.frame_on::<false>(codes, off, out)
        }
    }

    fn frame_on<const REV: bool>(&self, codes: &[u8], off: usize, out: &mut Vec<Seg>) -> u64 {
        let (n, step) = (codes.len(), self.step);
        if self.classic {
            let mut c = Classic::new();
            scan_frame::<REV>(codes, step, off, |_, i, _| c.push(self.tab.f32[i]));
            let mut total = 0u64;
            for (r, x, s) in c.segments(self.thresh as f32) {
                // hexamer's positions: partial[i] holds the sum through the
                // hexamer starting at i - 3 of the frame
                let (i, mx) = (3 + r * step, 3 + x * step);
                total += (mx - i) as u64;
                let (start, end) = if REV {
                    (n - mx - off, n - i - off)
                } else {
                    (i + off + 1, mx + off + 1)
                };
                out.push(Seg {
                    start,
                    end,
                    score: Score::Single(s),
                    reverse: REV,
                });
            }
            return total;
        }
        let mut e = Exact::new(self.thresh_micro);
        scan_frame::<REV>(codes, step, off, |m, i, clean| {
            if clean {
                e.push(m, self.tab.micro[i]);
            } else {
                e.flush();
            }
        });
        e.flush();
        for (a, b, s) in e.out {
            // every base of hexamers a..=b of the strand
            let (first, last) = (off + a * step, off + b * step + 5);
            let (start, end) = if REV {
                (n - last, n - first)
            } else {
                (first + 1, last + 1)
            };
            out.push(Seg {
                start,
                end,
                score: Score::Micro(s),
                reverse: REV,
            });
        }
        0
    }
}

/// Segments in the command's output order: by position, strand, score.
pub(crate) fn sort_segs(segs: &mut [Seg]) {
    segs.sort_unstable_by(|a, b| {
        (a.start, a.end, a.reverse)
            .cmp(&(b.start, b.end, b.reverse))
            .then(a.score.key().cmp(&b.score.key()))
    });
}

/// Keeps the best of overlapping segments (--best): from the highest score
/// down (ties by position), a segment is dropped if a kept one overlaps at
/// least half of the shorter of the two, on either strand and in any frame.
/// Kept segments can still overlap a little, as exons' segments often do at
/// their ends. The order of `segs` is kept.
pub(crate) fn best_only(segs: &mut Vec<Seg>) {
    let mut order: Vec<usize> = (0..segs.len()).collect();
    let at = |s: &Seg| (s.start, s.end, s.reverse);
    order.sort_unstable_by(|&i, &j| {
        (segs[j].score.key().cmp(&segs[i].score.key())).then(at(&segs[i]).cmp(&at(&segs[j])))
    });
    // kept segments by (start, index), to their end; a kept segment that
    // overlaps [s, e] starts in [s - longest kept + 1, e]
    let mut kept: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    let mut longest = 0;
    let mut keep = vec![false; segs.len()];
    for i in order {
        let (s, e) = (segs[i].start, segs[i].end);
        let len = e - s + 1;
        let from = (s + 1).saturating_sub(longest);
        let clash = kept
            .range((from, 0)..=(e, usize::MAX))
            .any(|(&(ks, _), &ke)| {
                let shared = (e.min(ke) + 1).saturating_sub(s.max(ks));
                2 * shared >= len.min(ke - ks + 1) && shared > 0
            });
        if !clash {
            kept.insert((s, i), e);
            longest = longest.max(len);
            keep[i] = true;
        }
    }
    let mut k = 0;
    segs.retain(|_| {
        k += 1;
        keep[k - 1]
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::util::Rng;

    /// Maximal segments by their definition (Ruzzo and Tompa): positive
    /// segments all of whose proper subsegments score less, and that no
    /// larger such segment contains. Slow; for short inputs.
    fn brute_maximal(x: &[f64]) -> Vec<(usize, usize)> {
        let sum = |a: usize, b: usize| x[a..=b].iter().sum::<f64>();
        let n = x.len();
        let mut good = Vec::new();
        for a in 0..n {
            for b in a..n {
                let s = sum(a, b);
                let ok = s > 0.0
                    && (a..=b).all(|a2| (a2..=b).all(|b2| (a2, b2) == (a, b) || sum(a2, b2) < s));
                if ok {
                    good.push((a, b));
                }
            }
        }
        good.iter()
            .copied()
            .filter(|&(a, b)| {
                !good
                    .iter()
                    .any(|&(a2, b2)| (a2, b2) != (a, b) && a2 <= a && b <= b2)
            })
            .collect()
    }

    /// Exact's segments of small whole numbers (`None`: a barrier).
    fn exact(x: &[Option<f64>]) -> Vec<(usize, usize, f64)> {
        let mut e = Exact::new(i64::MIN);
        for (m, v) in x.iter().enumerate() {
            match v {
                Some(v) => e.push(m, *v as i64),
                None => e.flush(),
            }
        }
        e.flush();
        e.out
            .into_iter()
            .map(|(a, b, s)| (a, b, s as f64))
            .collect()
    }

    #[test]
    fn exact_segments_are_the_maximal_ones() {
        let mut rng = Rng::new(3);
        for _ in 0..3000 {
            let n = 1 + rng.below(12) as usize;
            // small integers: many ties and zeros
            let x: Vec<f64> = (0..n).map(|_| rng.below(9) as f64 - 5.0).collect();
            let got: Vec<(usize, usize)> = exact(&x.iter().map(|&v| Some(v)).collect::<Vec<_>>())
                .into_iter()
                .map(|(a, b, s)| {
                    assert_eq!(s, x[a..=b].iter().sum::<f64>());
                    (a, b)
                })
                .collect();
            assert_eq!(got, brute_maximal(&x), "{x:?}");
        }
    }

    #[test]
    fn barriers_split_segments() {
        let mut rng = Rng::new(5);
        for _ in 0..2000 {
            let n = 1 + rng.below(16) as usize;
            let x: Vec<Option<f64>> = (0..n)
                .map(|_| (rng.below(6) != 0).then(|| rng.below(9) as f64 - 4.0))
                .collect();
            // each run between barriers on its own
            let mut want = Vec::new();
            let mut from = 0;
            for end in (0..=n).filter(|&i| i == n || x[i].is_none()) {
                let part: Vec<f64> = x[from..end].iter().map(|v| v.unwrap()).collect();
                want.extend(
                    brute_maximal(&part)
                        .into_iter()
                        .map(|(a, b)| (a + from, b + from)),
                );
                from = end + 1;
            }
            let got: Vec<(usize, usize)> = exact(&x).into_iter().map(|(a, b, _)| (a, b)).collect();
            assert_eq!(got, want, "{x:?}");
        }
    }

    /// hexamer.c's processPartial, arrays and all, on one frame's sums.
    fn c_process_partial(p: &[f32], thresh: f32) -> Vec<(usize, usize, f32)> {
        let n = p.len();
        let (mut mins, mut maxes) = (vec![0; n], vec![0; n]);
        let mut k = 0;
        for i in 0..n {
            if p[i] < p[k] {
                k = i;
            }
            mins[i] = k;
        }
        k = n - 1;
        for i in (0..n).rev() {
            if p[i] > p[k] {
                k = i;
            }
            maxes[i] = k;
        }
        (0..n)
            .filter(|&i| mins[maxes[i]] == i && p[maxes[i]] - p[i] > thresh)
            .map(|i| (i, maxes[i], p[maxes[i]] - p[i]))
            .collect()
    }

    #[test]
    fn classic_segments_are_process_partials() {
        let mut rng = Rng::new(9);
        for _ in 0..5000 {
            let n = 1 + rng.below(40) as usize;
            let v: Vec<f32> = (0..n).map(|_| rng.below(7) as f32 - 3.5).collect();
            let thresh = [0.0f32, -1.0, 2.0][rng.below(3) as usize];
            let mut c = Classic::new();
            let mut p = Vec::new();
            let mut s = 0f32;
            for &x in &v {
                c.push(x);
                s += x;
                p.push(s);
            }
            assert_eq!(c.segments(thresh), c_process_partial(&p, thresh), "{v:?}");
        }
    }

    fn codes(s: &str) -> Vec<u8> {
        let mut c = Vec::new();
        codes_of(s.as_bytes(), &mut c);
        c
    }

    fn index(s: &[u8]) -> usize {
        s.iter()
            .fold(0, |i, &b| (i << 2) | CODE[b as usize] as usize)
    }

    #[test]
    fn frames_read_both_strands() {
        // odd length: the middle base is complemented on the reverse strand
        let s = "ACGTTGCAAGT";
        let rc = String::from_utf8(seq::revcomp_of(s.as_bytes())).unwrap();
        for (rev, strand) in [(false, s), (true, rc.as_str())] {
            for (step, off) in [(3, 0), (3, 1), (3, 2), (1, 0)] {
                let mut got = Vec::new();
                let c = codes(s);
                let f = |m: usize, i: usize, clean: bool| got.push((m, i, clean));
                if rev {
                    scan_frame::<true>(&c, step, off, f);
                } else {
                    scan_frame::<false>(&c, step, off, f);
                }
                let b = strand.as_bytes();
                let want: Vec<(usize, usize, bool)> = (off..)
                    .step_by(step)
                    .take_while(|p| p + 6 <= b.len())
                    .enumerate()
                    .map(|(m, p)| (m, index(&b[p..p + 6]), true))
                    .collect();
                assert_eq!(got, want, "rev {rev} step {step} off {off}");
            }
        }
    }

    #[test]
    fn non_acgt_marks_hexamers() {
        let c = codes("ACGTNACGTACGTA");
        let mut clean = Vec::new();
        scan_frame::<false>(&c, 1, 0, |_, _, ok| clean.push(ok));
        // hexamers starting at 0..=4 hold the N at 4
        assert_eq!(
            clean,
            [false, false, false, false, false, true, true, true, true]
        );
    }

    #[test]
    fn training_hexamers_leave_out_the_last_codon() {
        let mut got = Vec::new();
        each_training_hexamer(&codes("ATGAAACCCTAA"), false, |h| got.push(h));
        assert_eq!(
            got,
            [Some(index(b"ATGAAA")), Some(index(b"AAACCC"))],
            "codon pairs 1-2, 2-3; not 3-4 (the stop)"
        );
        got.clear();
        // as hextable's `i < len-3`, a trailing partial codon is no codon
        each_training_hexamer(&codes("ATGAAACCCTA"), false, |h| got.push(h));
        assert_eq!(got.len(), 2);
        got.clear();
        each_training_hexamer(&codes("ATGAAACCN"), false, |h| got.push(h));
        assert_eq!(got, [Some(index(b"ATGAAA"))]);
        got.clear();
        each_training_hexamer(&codes("ATGNAACCCTTT"), false, |h| got.push(h));
        assert_eq!(got, [None, None]);
        got.clear();
        each_training_hexamer(&codes("ATGAAAC"), true, |h| got.push(h));
        assert_eq!(got, [Some(index(b"ATGAAA")), Some(index(b"TGAAAC"))]);
    }

    #[test]
    fn standard_stops_are_hextables() {
        let s = stop_codons(1).unwrap();
        let idx: Vec<usize> = (0..64).filter(|&i| s[i]).collect();
        // TAA, TAG, TGA: hextable's 48, 50, 56
        assert_eq!(idx, [48, 50, 56]);
        let mt = stop_codons(2).unwrap();
        let idx: Vec<usize> = (0..64).filter(|&i| mt[i]).collect();
        // AGA, AGG, TAA, TAG
        assert_eq!(idx, [8, 10, 48, 50]);
        assert!(stop_codons(7).is_err());
    }

    #[test]
    fn composition_keys_are_compositions() {
        let mut seen = std::collections::HashMap::new();
        for i in 0..NHEX {
            let mut comp = [0; 4];
            let mut j = i;
            for _ in 0..6 {
                comp[j & 3] += 1;
                j >>= 2;
            }
            let k = comp_key(i);
            assert_eq!(*seen.entry(k).or_insert(comp), comp);
        }
        assert_eq!(seen.len(), 84);
    }

    #[test]
    fn tables_round_trip() {
        let t: Vec<f32> = (0..NHEX)
            .map(|i| {
                if i % 11 == 0 {
                    STOP
                } else {
                    (i as f32 - 2000.0) / 700.0
                }
            })
            .collect();
        let text = format_table(&t);
        let back = parse_table(std::str::from_utf8(&text).unwrap(), "t").unwrap();
        let err = parse_table("1 2 3", "t").err().unwrap().to_string();
        assert!(err.contains("t has 3 numbers"), "{err}");
        let err = parse_table("1 x 3", "t").err().unwrap().to_string();
        assert!(err.contains("entry 2 is 'x'"), "{err}");
        for (a, b) in t.iter().zip(&back.f32) {
            assert!((a - b).abs() < 0.0006, "{a} {b}");
        }
        assert_eq!(&text[..16], b"  -100.0  -2.856");
        // a trained table is its text, read back
        let tr = Table::from_scores(&t);
        assert_eq!(tr.text, text);
        assert_eq!((tr.f32.clone(), tr.micro.clone()), (back.f32, back.micro));
    }

    /// The library's segments are the command's: the same segments, sorted
    /// as it writes them, 0-based, with each frame where its codons start.
    #[test]
    fn segments_are_the_commands() {
        let mut rng = Rng::new(13);
        let scores: Vec<String> = (0..NHEX)
            .map(|_| format!("{:.3}", rng.below(4000) as f64 / 1000.0 - 1.9))
            .collect();
        let table = Table::parse(&scores.join(" ")).unwrap();
        for _ in 0..300 {
            let n = rng.below(300) as usize;
            let s: Vec<u8> = (0..n).map(|_| b"ACGTN"[rng.below(5) as usize]).collect();
            let opts = Options {
                threshold: rng.below(6) as f64,
                every_position: rng.below(4) == 0,
                best: rng.below(2) == 1,
            };
            let sc = Scanner::new(table.clone(), opts).unwrap();
            let got = sc.segments(&s);
            let mut want = Vec::new();
            for k in 0..sc.frames() {
                sc.frame(&codes(std::str::from_utf8(&s).unwrap()), k, &mut want);
            }
            if sc.best {
                best_only(&mut want);
            }
            sort_segs(&mut want);
            assert_eq!(got.len(), want.len());
            for (g, w) in got.iter().zip(&want) {
                assert_eq!((g.start + 1, g.end, g.reverse), (w.start, w.end, w.reverse));
                assert_eq!(g.bits, w.score.key() as f64 / MICRO);
                // the frame's codons start a whole number of codons from
                // the segment's start on its strand
                let from_strand_start = if g.reverse { n - g.end } else { g.start };
                assert_eq!(from_strand_start % sc.step, g.frame as usize);
                assert!((g.end - g.start) % sc.step == 0 && g.end - g.start >= 6);
            }
        }
    }

    /// --best against a plain quadratic version, on random segments with
    /// many ties and nested, abutting and one-base overlaps.
    #[test]
    fn best_keeps_the_best_of_overlapping() {
        let half = |a: &Seg, b: &Seg| {
            let shared = (a.end.min(b.end) + 1).saturating_sub(a.start.max(b.start));
            let short = (a.end - a.start).min(b.end - b.start) + 1;
            shared > 0 && 2 * shared >= short
        };
        let mut rng = Rng::new(11);
        for _ in 0..3000 {
            let n = rng.below(25) as usize;
            let mut segs: Vec<Seg> = (0..n)
                .map(|_| {
                    let start = 1 + rng.below(60) as usize;
                    Seg {
                        start,
                        end: start + rng.below(30) as usize,
                        score: Score::Micro(rng.below(8) as i64),
                        reverse: rng.below(2) == 1,
                    }
                })
                .collect();
            let mut order: Vec<&Seg> = segs.iter().collect();
            order.sort_by_key(|s| (-s.score.key(), s.start, s.end, s.reverse));
            let mut want: Vec<&Seg> = Vec::new();
            for s in order {
                if !want.iter().any(|k| half(s, k)) {
                    want.push(s);
                }
            }
            let key = |s: &Seg| (s.start, s.end, s.reverse, s.score.key());
            let mut want: Vec<_> = want.into_iter().map(key).collect();
            want.sort();
            let before: Vec<_> = segs.iter().map(key).collect();
            best_only(&mut segs);
            let got: Vec<_> = segs.iter().map(key).collect();
            // the order is kept
            let mut it = before.iter();
            assert!(got.iter().all(|g| it.any(|b| b == g)));
            let mut got = got;
            got.sort();
            assert_eq!(got, want);
        }
    }
}
