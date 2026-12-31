//! Translation with NCBI genetic codes, IUPAC-aware: an ambiguous codon
//! gets an amino acid when every base it could stand for agrees
//! (e.g. GCN -> A, YTR -> L), otherwise X.

use anyhow::{bail, Result};

/// NCBI translation tables, amino acids in TCAG codon order (verified
/// against NCBI's gc.prt / EMBOSS EGC files).
pub const TABLES: &[(u8, &str, &[u8; 64])] = &[
    (
        1,
        "Standard",
        b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    ),
    (
        2,
        "Vertebrate Mitochondrial",
        b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
    ),
    (
        3,
        "Yeast Mitochondrial",
        b"FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    ),
    (
        4,
        "Mold, Protozoan, Coelenterate Mitochondrial; Mycoplasma",
        b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    ),
    (
        5,
        "Invertebrate Mitochondrial",
        b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
    ),
    (
        6,
        "Ciliate, Dasycladacean and Hexamita Nuclear",
        b"FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    ),
    (
        9,
        "Echinoderm and Flatworm Mitochondrial",
        b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
    ),
    (
        10,
        "Euplotid Nuclear",
        b"FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    ),
    (
        11,
        "Bacterial, Archaeal and Plant Plastid",
        b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    ),
    (
        12,
        "Alternative Yeast Nuclear",
        b"FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    ),
    (
        13,
        "Ascidian Mitochondrial",
        b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG",
    ),
    (
        14,
        "Alternative Flatworm Mitochondrial",
        b"FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
    ),
    (
        15,
        "Blepharisma Nuclear",
        b"FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    ),
    (
        16,
        "Chlorophycean Mitochondrial",
        b"FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    ),
    (
        21,
        "Trematode Mitochondrial",
        b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
    ),
    (
        22,
        "Scenedesmus obliquus Mitochondrial",
        b"FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    ),
    (
        23,
        "Thraustochytrium Mitochondrial",
        b"FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    ),
    (
        24,
        "Rhabdopleuridae Mitochondrial",
        b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
    ),
    (
        25,
        "Candidate Division SR1 and Gracilibacteria",
        b"FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    ),
    (
        26,
        "Pachysolen tannophilus Nuclear",
        b"FFLLSSSSYY**CC*WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    ),
    (
        29,
        "Mesodinium Nuclear",
        b"FFLLSSSSYYYYCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    ),
    (
        30,
        "Peritrich Nuclear",
        b"FFLLSSSSYYEECC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    ),
    (
        33,
        "Cephalodiscidae Mitochondrial",
        b"FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
    ),
];

/// Start codons of each table in [`TABLES`] ('M' where a codon can start a
/// protein), from NCBI's gc.prt (via Biopython 1.85). EMBOSS's copies lack
/// some newer ones (GTG in table 3; TTG, ATA and GTG in table 13).
pub const STARTS: &[(u8, &[u8; 64])] = &[
    (
        1,
        b"---M---------------M---------------M----------------------------",
    ),
    (
        2,
        b"--------------------------------MMMM---------------M------------",
    ),
    (
        3,
        b"----------------------------------MM---------------M------------",
    ),
    (
        4,
        b"--MM---------------M------------MMMM---------------M------------",
    ),
    (
        5,
        b"---M----------------------------MMMM---------------M------------",
    ),
    (
        6,
        b"-----------------------------------M----------------------------",
    ),
    (
        9,
        b"-----------------------------------M---------------M------------",
    ),
    (
        10,
        b"-----------------------------------M----------------------------",
    ),
    (
        11,
        b"---M---------------M------------MMMM---------------M------------",
    ),
    (
        12,
        b"-------------------M---------------M----------------------------",
    ),
    (
        13,
        b"---M------------------------------MM---------------M------------",
    ),
    (
        14,
        b"-----------------------------------M----------------------------",
    ),
    (
        15,
        b"-----------------------------------M----------------------------",
    ),
    (
        16,
        b"-----------------------------------M----------------------------",
    ),
    (
        21,
        b"-----------------------------------M---------------M------------",
    ),
    (
        22,
        b"-----------------------------------M----------------------------",
    ),
    (
        23,
        b"--------------------------------M--M---------------M------------",
    ),
    (
        24,
        b"---M---------------M---------------M---------------M------------",
    ),
    (
        25,
        b"---M-------------------------------M---------------M------------",
    ),
    (
        26,
        b"-------------------M---------------M----------------------------",
    ),
    (
        29,
        b"-----------------------------------M----------------------------",
    ),
    (
        30,
        b"-----------------------------------M----------------------------",
    ),
    (
        33,
        b"---M---------------M---------------M---------------M------------",
    ),
];

/// Base -> 5-bit code: IUPAC bitmask (T=1, C=2, A=4, G=8, matching TCAG
/// order), 16 = gap, 0 = invalid.
const fn make_code() -> [u8; 256] {
    let mut t = [0u8; 256];
    let pairs: [(u8, u8); 16] = [
        (b'T', 1),
        (b'U', 1),
        (b'C', 2),
        (b'A', 4),
        (b'G', 8),
        (b'Y', 1 | 2),
        (b'R', 4 | 8),
        (b'W', 1 | 4),
        (b'S', 2 | 8),
        (b'K', 1 | 8),
        (b'M', 2 | 4),
        (b'B', 1 | 2 | 8),
        (b'D', 1 | 4 | 8),
        (b'H', 1 | 2 | 4),
        (b'V', 2 | 4 | 8),
        (b'N', 15),
    ];
    let mut k = 0;
    while k < pairs.len() {
        t[pairs[k].0 as usize] = pairs[k].1;
        t[(pairs[k].0 + 32) as usize] = pairs[k].1;
        k += 1;
    }
    t[b'-' as usize] = 16;
    t[b'.' as usize] = 16;
    t
}

static CODE: [u8; 256] = make_code();

/// CODE pre-shifted into codon-index position (first and second base).
const fn shifted(shift: u32) -> [u16; 256] {
    let c = make_code();
    let mut t = [0u16; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = (c[i] as u16) << shift;
        i += 1;
    }
    t
}
static CODE0: [u16; 256] = shifted(10);
static CODE1: [u16; 256] = shifted(5);

const LUT: usize = 32 * 32 * 32;

/// A codon lookup table for one genetic code.
///
/// ```
/// use mmft::translate::Code;
///
/// let mut aa = Vec::new();
/// Code::new(1)?.translate(b"ATGGCNTAAtg", &mut aa); // GCN is A whatever N is
/// assert_eq!(aa, b"MA*"); // the partial codon is dropped
///
/// aa.clear();
/// Code::new(2)?.translate(b"TGAAGA", &mut aa); // vertebrate mitochondrial
/// assert_eq!(aa, b"W*");
/// # Ok::<(), anyhow::Error>(())
/// ```
#[derive(Clone)]
pub struct Code {
    lut: Box<[u8; LUT]>,
}

impl std::fmt::Debug for Code {
    /// `Code { .. }`: the lookup table is 32,768 bytes.
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.debug_struct("Code").finish_non_exhaustive()
    }
}

impl Code {
    /// The table for NCBI genetic code `table` (1 standard, 2 vertebrate
    /// mitochondrial, 11 bacterial and plastid, ...: any in [`TABLES`]).
    ///
    /// # Errors
    ///
    /// When `table` is not in [`TABLES`]; the message lists the codes there
    /// are.
    pub fn new(table: u8) -> Result<Code> {
        let Some(&(_, _, aas)) = TABLES.iter().find(|t| t.0 == table) else {
            let ids: Vec<String> = TABLES.iter().map(|t| t.0.to_string()).collect();
            bail!(
                "unknown genetic code {table}; available: {}",
                ids.join(", ")
            );
        };
        let mut lut = Box::new([b'X'; LUT]);
        for c1 in 0..32usize {
            for c2 in 0..32usize {
                for c3 in 0..32usize {
                    let idx = (c1 << 10) | (c2 << 5) | c3;
                    let codes = [c1, c2, c3];
                    if codes.iter().all(|&c| c == 16) {
                        lut[idx] = b'-';
                        continue;
                    }
                    if codes.iter().any(|&c| c == 0 || c > 15) {
                        continue;
                    }
                    let mut aa: Option<u8> = None;
                    let mut same = true;
                    for b1 in 0..4 {
                        if c1 & (1 << b1) == 0 {
                            continue;
                        }
                        for b2 in 0..4 {
                            if c2 & (1 << b2) == 0 {
                                continue;
                            }
                            for b3 in 0..4 {
                                if c3 & (1 << b3) == 0 {
                                    continue;
                                }
                                let a = aas[b1 * 16 + b2 * 4 + b3];
                                match aa {
                                    None => aa = Some(a),
                                    Some(x) if x != a => same = false,
                                    _ => {}
                                }
                            }
                        }
                    }
                    if same {
                        lut[idx] = aa.unwrap_or(b'X');
                    }
                }
            }
        }
        Ok(Code { lut })
    }

    /// The amino acid of the codon `c[..3]`, as [`translate`](Self::translate)
    /// gives it.
    #[inline]
    pub fn aa(&self, c: &[u8]) -> u8 {
        let idx = CODE0[c[0] as usize] | CODE1[c[1] as usize] | CODE[c[2] as usize] as u16;
        self.lut[idx as usize & (LUT - 1)]
    }

    /// Appends the translation of whole codons of `seq` to `out` (a
    /// trailing partial codon is dropped).
    #[inline]
    pub fn translate(&self, seq: &[u8], out: &mut Vec<u8>) {
        let n = seq.len() / 3;
        out.reserve(n);
        let base = out.len();
        let lut: &[u8; LUT] = &self.lut;
        for (d, c) in out.spare_capacity_mut()[..n]
            .iter_mut()
            .zip(seq.chunks_exact(3))
        {
            let idx = CODE0[c[0] as usize] | CODE1[c[1] as usize] | CODE[c[2] as usize] as u16;
            d.write(lut[idx as usize & (LUT - 1)]);
        }
        // Safety: the first n spare bytes were just written
        unsafe { out.set_len(base + n) };
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_table_has_its_starts() {
        assert_eq!(TABLES.len(), STARTS.len());
        let codon = |s: &[u8]| {
            let i = |b| b"TCAG".iter().position(|&x| x == b).unwrap();
            i(s[0]) * 16 + i(s[1]) * 4 + i(s[2])
        };
        for ((id, _, aas), (sid, starts)) in TABLES.iter().zip(STARTS) {
            assert_eq!(id, sid);
            // ATG starts every code; no stop codon is a start
            assert_eq!(starts[codon(b"ATG")], b'M', "table {id}");
            assert!((0..64).all(|i| !(starts[i] == b'M' && aas[i] == b'*')));
        }
        let s11 = STARTS.iter().find(|t| t.0 == 11).unwrap().1;
        let n: Vec<usize> = (0..64).filter(|&i| s11[i] == b'M').collect();
        let want: Vec<usize> = [&b"TTG"[..], b"CTG", b"ATT", b"ATC", b"ATA", b"ATG", b"GTG"]
            .iter()
            .map(|c| codon(c))
            .collect::<std::collections::BTreeSet<_>>()
            .into_iter()
            .collect();
        assert_eq!(n, want);
    }

    #[test]
    fn standard_and_ambiguous() {
        let c = Code::new(1).unwrap();
        let mut o = vec![];
        c.translate(b"ATGGCNTAAtggYTRNNN---AT", &mut o);
        assert_eq!(&o, b"MA*WLX-");
        let m = Code::new(2).unwrap();
        o.clear();
        m.translate(b"AGAATATGA", &mut o);
        assert_eq!(&o, b"*MW");
    }
}
