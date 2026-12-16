//! The library as a user calls it: regions, why an index can't be used,
//! `threads = 0`, BGZF levels, IDs on every record type, FASTA in pieces.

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
    let mut out = Out::open(&gz, 0).unwrap();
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
    mmft::scan(&gz, 0, Want::default(), |r| {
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
        let mut out = Out::open_with_level(&p, 2, level).unwrap();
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
    let mut out = Out::open(&p, 2).unwrap();
    out.fasta(b"chr1", &seq, 60).unwrap();
    out.finish().unwrap();
    assert_eq!(std::fs::read(&p).unwrap(), l6);
}

#[test]
fn fasta_pieces_on_every_kind_of_input() {
    // ~13 MB: a single-line chromosome, a wrapped CRLF one, many short
    // records; so several 4 MiB chunks and BGZF jobs, cut anywhere
    let d = Dir::new("pieces");
    let mut x = 7u64;
    let mut base = || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        b"ACGTNacgt"[(x % 9) as usize]
    };
    let mut fa = Vec::new();
    fa.extend(b">chr1 one line\n");
    fa.extend((0..5_000_000).map(|_| base()));
    fa.extend(b"\n>chr2 wrapped, CRLF\r\n");
    for _ in 0..50_000 {
        fa.extend((0..60).map(|_| base()));
        fa.extend(b"\r\n");
    }
    for i in 0..20_000 {
        fa.extend(format!(">ctg{i}\n").bytes());
        for _ in 0..(i % 7) {
            fa.extend((0..37).map(|_| base()));
            fa.push(b'\n');
        }
    }
    let plain = d.0.join("g.fa");
    std::fs::write(&plain, &fa).unwrap();
    let mut want = Vec::new();
    let mut r = mmft::open(&plain).unwrap();
    while let Some(rec) = r.next().unwrap() {
        want.push((rec.head.to_vec(), rec.raw.to_vec()));
    }
    assert_eq!(want.len(), 20_002);

    let gz = d.0.join("g.gz");
    let mut w = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    w.write_all(&fa).unwrap();
    std::fs::write(&gz, w.finish().unwrap()).unwrap();
    let bgz = d.0.join("g.fa.gz");
    let mut out = Out::open(&bgz, 4).unwrap();
    out.write_all(&fa).unwrap();
    out.finish().unwrap();

    let read = |mut r: mmft::Reader, threads: usize| {
        let mut got: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        let mut outputs = 0;
        mmft::fasta_pieces(
            &mut r,
            threads,
            || (),
            Vec::new,
            |_, o: &mut Vec<(Option<Vec<u8>>, Vec<u8>)>, p| {
                o.push((p.head.map(<[u8]>::to_vec), p.raw.to_vec()))
            },
            |o| {
                outputs += 1;
                for (h, raw) in o {
                    match h {
                        Some(h) => got.push((h, raw)),
                        None => got.last_mut().unwrap().1.extend(raw),
                    }
                }
                Ok(true)
            },
        )
        .unwrap();
        (got, outputs)
    };
    for threads in [1, 4] {
        for (name, r) in [
            ("plain", mmft::open(&plain).unwrap()),
            ("gzip", mmft::open(&gz).unwrap()),
            ("BGZF", mmft::open(&bgz).unwrap()),
            (
                "stream",
                mmft::Reader::new(std::io::Cursor::new(fa.clone())),
            ),
        ] {
            let (got, outputs) = read(r, threads);
            assert!(got == want, "{name}, {threads} threads");
            assert!(outputs > 4, "{name}: {outputs} outputs");
        }
    }
    // after reading some records first, the rest
    let mut r = mmft::open(&bgz).unwrap();
    r.next().unwrap();
    r.next().unwrap();
    let (got, _) = read(r, 4);
    assert!(got == want[2..]);
}

/// Every way of reading every kind of input counts each byte of the file
/// once: the progress hook's total is the file's size, from a few calls.
#[test]
fn progress_counts_each_file_byte_once() {
    use std::io::Read;
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
    use std::sync::Arc;

    let d = Dir::new("progress");
    let mut x = 11u64;
    let mut base = || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        b"ACGTNacgt"[(x % 9) as usize]
    };
    // ~9 MB of FASTA (several 4 MiB chunks and BGZF jobs), ~3 MB of FASTQ
    let mut fa = Vec::new();
    for i in 0..300 {
        fa.extend(format!(">s{i} rec\n").bytes());
        for _ in 0..500 {
            fa.extend((0..60).map(|_| base()));
            fa.push(b'\n');
        }
    }
    let mut fq = Vec::new();
    for i in 0..20_000 {
        let s: Vec<u8> = (0..70).map(|_| base()).collect();
        fq.extend(format!("@r{i}\n").bytes());
        fq.extend(&s);
        fq.extend(b"\n+\n");
        fq.extend(std::iter::repeat_n(b'I', s.len()));
        fq.push(b'\n');
    }
    let gzip = |v: &[u8]| {
        let mut w = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        w.write_all(v).unwrap();
        w.finish().unwrap()
    };
    let mut files: Vec<(PathBuf, bool)> = Vec::new();
    for (stem, data, fasta) in [("a.fa", &fa, true), ("r.fq", &fq, false)] {
        let p = d.0.join(stem);
        std::fs::write(&p, data).unwrap();
        files.push((p, fasta));
        let p = d.0.join(format!("{stem}.gz"));
        std::fs::write(&p, gzip(data)).unwrap();
        files.push((p, fasta));
        let p = d.0.join(format!("{stem}.bgz"));
        let mut out = Out::open(&p, 4).unwrap();
        out.write_all(data).unwrap();
        out.finish().unwrap();
        files.push((p, fasta));
        #[cfg(feature = "zstd")]
        {
            let p = d.0.join(format!("{stem}.zst"));
            std::fs::write(&p, zstd::encode_all(&data[..], 3).unwrap()).unwrap();
            files.push((p, fasta));
        }
    }
    // GenBank (read as converted FASTA, from a map), and an empty file
    let gb = d.0.join("x.gb");
    std::fs::write(
        &gb,
        "\nLOCUS       T1   8 bp    DNA     linear   PLN 01-JAN-2000\nFEATURES             Location/Qualifiers\nORIGIN\n        1 acgtacgt\n//\n",
    )
    .unwrap();
    files.push((gb, true));
    let empty = d.0.join("e.fa");
    std::fs::write(&empty, "").unwrap();
    files.push((empty, true));

    for (path, fasta) in &files {
        let size = std::fs::metadata(path).unwrap().len();
        for threads in [1, 4] {
            for how in ["next", "raw", "scan", "chunks"] {
                let (sum, calls) = (Arc::new(AtomicU64::new(0)), Arc::new(AtomicU64::new(0)));
                let (s, c) = (Arc::clone(&sum), Arc::clone(&calls));
                let mut opts = mmft::OpenOptions::new();
                opts.threads(threads).progress(move |n| {
                    assert!(n > 0);
                    s.fetch_add(n, Relaxed);
                    c.fetch_add(1, Relaxed);
                });
                let mut seen = 0u64;
                match how {
                    "next" => {
                        let mut r = opts.open(path).unwrap();
                        while let Some(rec) = r.next().unwrap() {
                            seen += rec.seq_len() as u64;
                        }
                    }
                    "raw" => {
                        let (mut r, _) = opts.open_raw(path).unwrap();
                        let mut v = Vec::new();
                        r.read_to_end(&mut v).unwrap();
                        seen = v.len() as u64;
                    }
                    "scan" => opts
                        .scan(path, Want::default(), |rec| {
                            seen += rec.len;
                            Ok(())
                        })
                        .unwrap(),
                    _ if *fasta => {
                        let mut r = opts.open(path).unwrap();
                        mmft::fasta_pieces(
                            &mut r,
                            threads,
                            || (),
                            || 0u64,
                            |_, o: &mut u64, p| *o += p.seq_len() as u64,
                            |o| {
                                seen += o;
                                Ok(true)
                            },
                        )
                        .unwrap();
                    }
                    _ => {
                        let mut r = opts.open(path).unwrap();
                        mmft::fastq_map(
                            &mut r,
                            threads,
                            |q| q.seq.len() as u64,
                            |n| {
                                seen += n;
                                Ok(())
                            },
                        )
                        .unwrap();
                    }
                }
                let what = format!("{} {how} at {threads} threads", path.display());
                assert!(size == 0 || seen > 0, "{what}: read nothing");
                assert_eq!(sum.load(Relaxed), size, "{what}");
                // per chunk, block or read: never per record
                assert!(
                    calls.load(Relaxed) <= size / 1024 + 4,
                    "{what}: {calls:?} calls"
                );
            }
        }
    }
}
