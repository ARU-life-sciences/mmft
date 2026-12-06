//! The library as a user calls it: regions, why an index can't be used,
//! `threads = 0`, BGZF levels, IDs on every record type.

use mmft::io::fai;
use mmft::{Indexed, Out, Want};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

/// A directory of the test's own, removed when dropped.
struct Dir(PathBuf);

impl Dir {
    fn new(name: &str) -> Dir {
        let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
            .join(format!("api-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        Dir(d)
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

const FA: &str = ">chr1 first\nACGTACGTAC\nGGGGCCCCTT\nA\n>chrUn\nTTTTGGGG\n>chrUn:1-4\nCCCC\n>HLA:A*01\nAACCGGTT\n";

fn index(fa: &Path) {
    let entries = fai::build(fa, 0).unwrap();
    fai::write_fai(
        &mut std::fs::File::create(fai::fai_path(fa)).unwrap(),
        &entries,
    )
    .unwrap();
}

#[test]
fn regions_as_samtools_writes_them() {
    let d = Dir::new("regions");
    let fa = d.0.join("g.fa");
    std::fs::write(&fa, FA).unwrap();
    index(&fa);
    let idx = Indexed::require(&fa).unwrap();
    let mut f = idx.fetcher().unwrap();
    let mut get = |r: &str| {
        let mut v = b">".to_vec(); // fetches append
        match f.fetch_region(&idx, r, &mut v) {
            Ok(()) => Ok(String::from_utf8(v[1..].to_vec()).unwrap()),
            Err(e) => {
                assert_eq!(v, b">", "{r}: an error appends nothing");
                Err(format!("{e:#}"))
            }
        }
    };
    let ok = [
        ("chr1", "ACGTACGTACGGGGCCCCTTA"),
        ("chr1:9-14", "ACGGGG"),
        (" chr1:9-14 ", "ACGGGG"),
        ("chr1:1,0-1,2", "CGG"),
        ("chr1:20-", "TA"),
        ("chr1:20", "TA"), // to the end, as samtools reads it
        ("chr1:-3", "ACG"),
        ("chr1:19-1k", "TTA"), // the end clipped
        ("chr1:21-21", "A"),
        ("chrUn:5-8", "GGGG"),
        ("{chrUn}:1-4", "TTTT"),
        ("{chrUn:1-4}", "CCCC"),
        ("{HLA:A*01}:3-4", "CC"),
        ("HLA:A*01", "AACCGGTT"), // "A*01" isn't a range
    ];
    for (r, want) in ok {
        assert_eq!(get(r).unwrap(), want, "{r}");
    }
    let bad = [
        (
            "chrUn:1-4",
            "region 'chrUn:1-4' is ambiguous: sequences 'chrUn' and 'chrUn:1-4' both exist; write {chrUn}:1-4 or {chrUn:1-4}",
        ),
        ("chr9:1-5", "no sequence 'chr9' in"),
        ("chr1:22-30", "region 'chr1:22-30' starts after the end of chr1 (21 bases)"),
        ("chr1:0-5", "positions are 1-based"),
        ("chr1:0", "positions are 1-based"),
        ("chr1:5-3", "start is after end"),
        ("{chr1", "missing '}'"),
        ("{chr1}x", "expected {NAME} or {NAME}:START-END"),
        ("", "empty region"),
    ];
    for (r, msg) in bad {
        let e = get(r).unwrap_err();
        assert!(e.contains(msg), "{r}: {e}");
    }
    // the region and the coordinates it gives
    let (e, s, t) = idx.region("chr1:9-14").unwrap();
    assert_eq!((e.name.as_slice(), s, t), (&b"chr1"[..], 8, 14));
    // the command reads every region the same way
    for (r, want) in ok {
        let o = Command::new(env!("CARGO_BIN_EXE_mmft"))
            .args(["extract", "-w", "0"])
            .arg(&fa)
            .arg(r)
            .output()
            .unwrap();
        assert!(
            o.status.success(),
            "{r}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        let out = String::from_utf8(o.stdout).unwrap();
        assert_eq!(out.lines().nth(1), Some(want), "mmft extract {r}");
    }
    let o = Command::new(env!("CARGO_BIN_EXE_mmft"))
        .arg("extract")
        .arg(&fa)
        .arg("chrUn:1-4")
        .output()
        .unwrap();
    assert!(String::from_utf8_lossy(&o.stderr).contains(bad[0].1));
}

#[test]
fn require_says_why_there_is_no_index() {
    let d = Dir::new("require");
    let why = |p: &Path| format!("{:#}", Indexed::require(p).err().expect("an error"));
    let fa = d.0.join("g.fa");
    std::fs::write(&fa, FA).unwrap();

    assert!(Indexed::open(&fa).unwrap().is_none());
    let e = why(&fa);
    assert!(
        e.contains("has no index") && e.contains("mmft faidx"),
        "{e}"
    );

    index(&fa);
    assert!(Indexed::require(&fa).is_ok());
    // older than the FASTA
    let old = std::time::SystemTime::UNIX_EPOCH + std::time::Duration::from_secs(1_000_000);
    std::fs::File::options()
        .write(true)
        .open(fai::fai_path(&fa))
        .unwrap()
        .set_modified(old)
        .unwrap();
    let e = why(&fa);
    assert!(e.contains("is older than") && e.contains("rebuild"), "{e}");
    // a FASTQ index
    std::fs::write(fai::fai_path(&fa), "r1\t4\t4\t4\t5\t14\n").unwrap();
    let e = why(&fa);
    assert!(e.contains("indexes FASTQ"), "{e}");

    // plain gzip
    let gz = d.0.join("g.fa.gz");
    let mut w = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    w.write_all(FA.as_bytes()).unwrap();
    std::fs::write(&gz, w.finish().unwrap()).unwrap();
    let e = why(&gz);
    assert!(
        e.contains("is plain gzip, not BGZF") && e.contains("bgzip"),
        "{e}"
    );

    // GenBank, even with a .fai beside it
    let gb = d.0.join("x.gb");
    std::fs::write(&gb, "LOCUS       X 4 bp DNA\nORIGIN\n        1 acgt\n//\n").unwrap();
    std::fs::write(fai::fai_path(&gb), "X\t4\t0\t4\t5\n").unwrap();
    let e = why(&gb);
    assert!(e.contains("is GenBank/EMBL"), "{e}");

    let e = why(&d.0.join("missing.fa"));
    assert!(e.contains("cannot open") && e.contains("missing.fa"), "{e}");
}

#[test]
fn zero_threads_means_the_default() {
    assert!(mmft::default_threads() >= 1);
    let d = Dir::new("threads");
    let gz = d.0.join("g.fa.gz");
    let mut out = Out::open(Some(&gz), 0).unwrap();
    for i in 0..300 {
        out.fasta(
            format!("s{i} d").as_bytes(),
            "ACGTTGCA".repeat(i + 1).as_bytes(),
            60,
        )
        .unwrap();
    }
    out.finish().unwrap();

    let mut lens = Vec::new();
    mmft::scan(Some(&gz), 0, Want::default(), |r| {
        lens.push((r.id().to_vec(), r.desc().map(<[u8]>::to_vec), r.len));
        Ok(())
    })
    .unwrap();
    assert_eq!(lens.len(), 300);
    assert_eq!(lens[9], (b"s9".to_vec(), Some(b"d".to_vec()), 80));

    let mut r = mmft::open_with_threads(&gz, 0).unwrap();
    let mut n = 0;
    while let Some(rec) = r.next().unwrap() {
        assert_eq!(rec.seq_len() as u64, lens[n].2);
        n += 1;
    }
    assert_eq!(n, 300);

    assert_eq!(fai::build(&gz, 0).unwrap().len(), 300);
    let idx = Indexed::open_or_build(&gz, 0).unwrap().unwrap();
    let mut b = Vec::new();
    idx.fetcher()
        .unwrap()
        .fetch_region(&idx, "s299:2398-", &mut b)
        .unwrap();
    assert_eq!(b, b"GCA");
}

#[test]
fn fastq_records_have_ids_too() {
    let fq = b"@r1 lane 1\nACGT\n+\nIIII\n@r2\nACGTACGT\n+\nIIIIIIII\n".to_vec();
    let mut r = mmft::Reader::new(std::io::Cursor::new(fq));
    let mut got = Vec::new();
    mmft::fastq_map(
        &mut r,
        0,
        |rec| (rec.id().to_vec(), rec.desc().map(<[u8]>::to_vec)),
        |x| {
            got.push(x);
            Ok(())
        },
    )
    .unwrap();
    assert_eq!(
        got,
        [
            (b"r1".to_vec(), Some(b"lane 1".to_vec())),
            (b"r2".to_vec(), None)
        ]
    );
}

#[test]
fn bgzf_levels() {
    let d = Dir::new("levels");
    let mut x = 1u64;
    let seq: Vec<u8> = (0..400_000)
        .map(|_| {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(x >> 62) as usize]
        })
        .collect();
    let size = |level: i32| {
        let p = d.0.join(format!("l{level}.fa.gz"));
        let mut out = Out::open_with_level(Some(&p), 2, level).unwrap();
        out.fasta(b"chr1", &seq, 60).unwrap();
        out.finish().unwrap();
        let mut r = mmft::open(&p).unwrap();
        assert_eq!(
            r.next().unwrap().unwrap().bases(),
            &seq[..],
            "level {level}"
        );
        std::fs::read(&p).unwrap()
    };
    let (l0, l1, l6, l12, l99) = (size(0), size(1), size(6), size(12), size(99));
    assert!(
        l0.len() > l1.len() && l1.len() > l12.len(),
        "{} {} {}",
        l0.len(),
        l1.len(),
        l12.len()
    );
    assert_eq!(l99, l6, "an unknown level is 6");
    // and Out::open is level 6
    let p = d.0.join("default.fa.gz");
    let mut out = Out::open(Some(&p), 2).unwrap();
    out.fasta(b"chr1", &seq, 60).unwrap();
    out.finish().unwrap();
    assert_eq!(std::fs::read(&p).unwrap(), l6);
}
