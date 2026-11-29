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
pub struct Code {
    lut: Box<[u8; LUT]>,
}

impl Code {
    /// The table for NCBI genetic code `table` (1 standard, 2 vertebrate
    /// mitochondrial, 11 bacterial and plastid, ...: any in [`TABLES`]).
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
