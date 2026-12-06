//! `RandomReader::read_virtual` against htslib: every chunk of a `.tbi`
//! made by `tabix`, over files made by `bgzip`. Needs bgzip and tabix on
//! PATH (e.g. `module load htslib-1.19/perl-5.38.0`); skipped without them.

use mmft::io::bgzf::{self, split_virtual, ParReader, RandomReader};
use std::collections::BTreeSet;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;

fn have(tool: &str) -> bool {
    Command::new(tool)
        .arg("--version")
        .output()
        .is_ok_and(|o| o.status.success())
}

fn run(cmd: &mut Command) {
    let o = cmd.output().unwrap();
    assert!(
        o.status.success(),
        "{cmd:?}: {}",
        String::from_utf8_lossy(&o.stderr)
    );
}

/// A sorted BED of `n` lines on each of `chroms`, with random bases for
/// names, so the file compresses poorly and tabix keeps many small bins;
/// some lines are long enough to cross blocks.
fn bed(chroms: &[&str], n: u64) -> Vec<u8> {
    let mut out = Vec::new();
    let mut x = 12345u64;
    let mut next = || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x
    };
    for c in chroms {
        let mut pos = 0u64;
        for i in 0..n {
            pos += next() % 60;
            let end = pos + 1 + next() % 3000;
            out.extend(format!("{c}\t{pos}\t{end}\t").into_bytes());
            let len = if i % 997 == 0 { 70_000 } else { 800 };
            out.extend((0..len).map(|_| b"ACGT"[(next() >> 20) as usize & 3]));
            out.push(b'\n');
        }
    }
    out
}

/// A bin number and its chunks (pairs of virtual offsets).
type Bin = (u32, Vec<(u64, u64)>);

struct Tbi {
    names: Vec<String>,
    /// per reference: its bins as (bin, chunks)
    bins: Vec<Vec<Bin>>,
    /// per reference: the linear index
    ioff: Vec<Vec<u64>>,
}

/// Parses a `.tbi` (BGZF-compressed, read with mmft's own reader).
fn read_tbi(path: &Path) -> Tbi {
    let mut raw = Vec::new();
    ParReader::new(Box::new(std::fs::File::open(path).unwrap()), 1)
        .read_to_end(&mut raw)
        .unwrap();
    assert_eq!(&raw[..4], b"TBI\x01");
    let mut at = 4;
    let mut i32_ = |raw: &[u8]| {
        let v = i32::from_le_bytes(raw[at..at + 4].try_into().unwrap());
        at += 4;
        v
    };
    let n_ref = i32_(&raw) as usize;
    for _ in 0..6 {
        i32_(&raw); // format, columns, meta, skip
    }
    let l_nm = i32_(&raw) as usize;
    let names = raw[at..at + l_nm]
        .split(|&b| b == 0)
        .filter(|s| !s.is_empty())
        .map(|s| String::from_utf8(s.to_vec()).unwrap())
        .collect::<Vec<_>>();
    at += l_nm;
    let u32_ = |raw: &[u8], at: &mut usize| {
        let v = u32::from_le_bytes(raw[*at..*at + 4].try_into().unwrap());
        *at += 4;
        v
    };
    let u64_ = |raw: &[u8], at: &mut usize| {
        let v = u64::from_le_bytes(raw[*at..*at + 8].try_into().unwrap());
        *at += 8;
        v
    };
    let (mut bins, mut ioff) = (Vec::new(), Vec::new());
    for _ in 0..n_ref {
        let n_bin = u32_(&raw, &mut at);
        let mut b = Vec::new();
        for _ in 0..n_bin {
            let bin = u32_(&raw, &mut at);
            let n_chunk = u32_(&raw, &mut at);
            let chunks = (0..n_chunk)
                .map(|_| (u64_(&raw, &mut at), u64_(&raw, &mut at)))
                .collect();
            b.push((bin, chunks));
        }
        let n_intv = u32_(&raw, &mut at);
        ioff.push((0..n_intv).map(|_| u64_(&raw, &mut at)).collect());
        bins.push(b);
    }
    assert_eq!(names.len(), n_ref);
    Tbi { names, bins, ioff }
}

/// The pseudo-bin holding each reference's start and end virtual offsets.
const META_BIN: u32 = 37450;

fn check(dir: &Path, name: &str, parts: &[&[&str]], n: u64) {
    // bgzip each part, and concatenate them (an EOF block between each)
    let gz = dir.join(format!("{name}.bed.gz"));
    let mut all = Vec::new();
    let mut z = Vec::new();
    for (i, chroms) in parts.iter().enumerate() {
        let text = bed(chroms, n);
        let p = dir.join(format!("{name}.{i}.bed"));
        std::fs::write(&p, &text).unwrap();
        run(Command::new("bgzip").arg("-f").arg(&p));
        z.extend(std::fs::read(p.with_extension("bed.gz")).unwrap());
        all.extend(text);
    }
    std::fs::write(&gz, &z).unwrap();
    run(Command::new("tabix").args(["-f", "-p", "bed"]).arg(&gz));
    let tbi = read_tbi(&PathBuf::from(format!("{}.tbi", gz.display())));

    // virtual offset -> uncompressed offset, from mmft's block list
    let blocks = bgzf::scan_blocks(&gz).unwrap();
    let total = all.len() as u64;
    let on_empty = std::cell::Cell::new(0);
    let u = |v: u64| {
        let (c, w) = split_virtual(v);
        match blocks.binary_search_by_key(&c, |b| b.0) {
            Ok(i) => blocks[i].1 + w as u64,
            // an empty (EOF) block, or the end of the file
            Err(i) => {
                assert_eq!(w, 0, "{v}");
                on_empty.set(on_empty.get() + 1);
                blocks.get(i).map_or(total, |b| b.1)
            }
        }
    };
    let line_starts: BTreeSet<u64> = std::iter::once(0)
        .chain(
            all.iter()
                .enumerate()
                .filter(|(_, &b)| b == b'\n')
                .map(|(i, _)| i as u64 + 1),
        )
        .collect();

    let mut r = RandomReader::open_unindexed(&gz).unwrap();
    let (mut chunks, mut at_block_end, mut bytes) = (0, 0, 0u64);
    for (ri, ref_name) in tbi.names.iter().enumerate() {
        let tag = format!("{ref_name}\t");
        let want: Vec<u64> = line_starts
            .iter()
            .copied()
            .filter(|&s| all[s as usize..].starts_with(tag.as_bytes()))
            .collect();
        let mut seen = BTreeSet::new();
        for (bin, cs) in &tbi.bins[ri] {
            let cs = if *bin == META_BIN { &cs[..1] } else { &cs[..] };
            for &(beg, end) in cs {
                let mut got = Vec::new();
                r.read_virtual(beg, end, &mut got).unwrap();
                let (ub, ue) = (u(beg), u(end));
                assert!(
                    got == all[ub as usize..ue as usize],
                    "{name}: chunk {beg}..{end}"
                );
                assert!(line_starts.contains(&ub) && line_starts.contains(&ue));
                for l in got.split_inclusive(|&b| b == b'\n') {
                    assert!(
                        l.starts_with(tag.as_bytes()),
                        "{name}: chunk of {ref_name} has another's line"
                    );
                }
                if *bin == META_BIN {
                    // the reference's whole span: exactly its lines
                    assert_eq!(
                        (ub, ue),
                        (
                            want[0],
                            *line_starts
                                .range(want[want.len() - 1] + 1..)
                                .next()
                                .unwrap()
                        )
                    );
                } else {
                    let mut p = ub;
                    while p < ue {
                        seen.insert(p);
                        p = *line_starts.range(p + 1..).next().unwrap();
                    }
                }
                // an end written as the end of a block's data, not the
                // start of the next block
                let (c, w) = split_virtual(end);
                if let Ok(i) = blocks.binary_search_by_key(&c, |b| b.0) {
                    let next = blocks.get(i + 1).map_or(total, |b| b.1);
                    at_block_end += (w > 0 && blocks[i].1 + w as u64 == next) as usize;
                }
                chunks += 1;
                bytes += got.len() as u64;
            }
        }
        // every line of the reference is in one of its bins
        assert!(
            want.iter().all(|s| seen.contains(s)),
            "{name}: {ref_name} lines missing from its bins"
        );
        // the linear index points at line starts
        for &v in tbi.ioff[ri].iter().filter(|&&v| v > 0) {
            assert!(line_starts.contains(&u(v)), "{name}: linear offset {v}");
        }
    }
    eprintln!(
        "{name}: {chunks} chunks ({bytes} bytes) read as htslib's offsets say; {at_block_end} end at the end of a block's data, {} offsets at an empty block or the end",
        on_empty.get()
    );
    assert!(chunks > 50);
}

#[test]
fn tabix_chunks_read_as_htslib_wrote_them() {
    if !have("bgzip") || !have("tabix") {
        eprintln!("skipped: needs bgzip and tabix (htslib) on PATH");
        return;
    }
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("tabix-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    check(&dir, "one", &[&["chr1", "chr2", "chr3"]], 8_000);
    // two bgzip files one after the other: an EOF block mid-file
    check(&dir, "two", &[&["chr1", "chr2"], &["chr3"]], 8_000);
    std::fs::remove_dir_all(&dir).unwrap();
}
