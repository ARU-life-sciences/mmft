//! End-to-end tests: run the built binary on small inputs.

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

const FA: &str = ">s1 first seq\nACGTACGTNNNNacgtac\nGG\n>s2\nTTTTGGGGCCCCAAAA\n>s3 third\nATGGCCTAA\n>s1dup dup of s1\nACGTACGTNNNNacgtacGG\n";

/// A test's own directory under cargo's target dir (not /tmp), removed when
/// dropped, so passing tests leave nothing behind.
struct TestDir(PathBuf);

impl std::ops::Deref for TestDir {
    type Target = PathBuf;
    fn deref(&self) -> &PathBuf {
        &self.0
    }
}

impl AsRef<Path> for TestDir {
    fn as_ref(&self) -> &Path {
        &self.0
    }
}

impl Drop for TestDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn dir(name: &str) -> TestDir {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("mmft-test-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    TestDir(d)
}

fn fixture(name: &str) -> (TestDir, PathBuf) {
    let d = dir(name);
    let f = d.join("t.fa");
    fs::write(&f, FA).unwrap();
    (d, f)
}

fn run(args: &[&str]) -> (String, String, bool) {
    run_stdin(args, None)
}

fn run_stdin(args: &[&str], input: Option<&[u8]>) -> (String, String, bool) {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmft"));
    c.args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    let mut child = c.spawn().unwrap();
    // feed stdin from a thread, so a big output can't fill its pipe first
    let mut stdin = child.stdin.take().unwrap();
    let data = input.map(<[u8]>::to_vec);
    let feed = std::thread::spawn(move || {
        if let Some(i) = data {
            let _ = stdin.write_all(&i);
        }
    });
    let o = child.wait_with_output().unwrap();
    feed.join().unwrap();
    (
        String::from_utf8(o.stdout).unwrap(),
        String::from_utf8(o.stderr).unwrap(),
        o.status.success(),
    )
}

fn ok(args: &[&str]) -> String {
    let (out, err, success) = run(args);
    assert!(success, "mmft {:?} failed: {err}", args);
    out
}

fn p(x: &Path) -> &str {
    x.to_str().unwrap()
}

#[test]
fn lengths_names_counts() {
    let (_d, f) = fixture("len");
    assert_eq!(ok(&["len", p(&f)]), "s1\t20\ns2\t16\ns3\t9\ns1dup\t20\n");
    assert_eq!(ok(&["names", p(&f)]), "s1\ns2\ns3\ns1dup\n");
    assert!(ok(&["names", "-f", p(&f)]).starts_with("s1 first seq\n"));
    assert_eq!(ok(&["num", p(&f)]), format!("{}\t4\t65\n", p(&f)));
    assert_eq!(ok(&["n50", p(&f)]), format!("{}\t20\n", p(&f)));
    // several files: file column added
    let two = ok(&["len", p(&f), p(&f)]);
    assert!(two.starts_with(&format!("{}\ts1\t20\n", p(&f))));
}

#[test]
fn stdin_and_gzip_inputs() {
    let (d, f) = fixture("gz");
    let (out, _, success) = run_stdin(&["len"], Some(FA.as_bytes()));
    assert!(success);
    assert_eq!(out, "s1\t20\ns2\t16\ns3\t9\ns1dup\t20\n");
    // plain gzip via flate2
    let gz = d.join("t.fa.gz");
    let mut e = flate_like_gzip(FA.as_bytes());
    fs::write(&gz, &mut e).unwrap();
    assert_eq!(ok(&["len", p(&gz)]), ok(&["len", p(&f)]));
    // BGZF written by mmft itself, then read back and indexed
    let bg = d.join("bg.fa.gz");
    ok(&["seq", "-o", p(&bg), p(&f)]);
    assert_eq!(ok(&["len", "--no-index", p(&bg)]), ok(&["len", p(&f)]));
    ok(&["faidx", p(&bg)]);
    assert!(d.join("bg.fa.gz.gzi").exists());
    assert_eq!(
        ok(&["extract", p(&bg), "s1:3-6", "s3"]),
        ">s1:3-6\nGTAC\n>s3\nATGGCCTAA\n"
    );
}

/// Minimal gzip writer (stored blocks) so the test needs no extra crates.
fn flate_like_gzip(data: &[u8]) -> Vec<u8> {
    let mut v = vec![0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 0xff];
    for (i, chunk) in data.chunks(65535).enumerate() {
        let last = (i + 1) * 65535 >= data.len();
        v.push(last as u8);
        let n = chunk.len() as u16;
        v.extend_from_slice(&n.to_le_bytes());
        v.extend_from_slice(&(!n).to_le_bytes());
        v.extend_from_slice(chunk);
    }
    v.extend_from_slice(&crc32(data).to_le_bytes());
    v.extend_from_slice(&(data.len() as u32).to_le_bytes());
    v
}

fn crc32(data: &[u8]) -> u32 {
    let mut c = !0u32;
    for &b in data {
        c ^= b as u32;
        for _ in 0..8 {
            c = if c & 1 != 0 {
                (c >> 1) ^ 0xedb88320
            } else {
                c >> 1
            };
        }
    }
    !c
}

#[test]
fn stats_and_composition() {
    let (_d, f) = fixture("stats");
    let s = ok(&["stats", p(&f)]);
    let lines: Vec<&str> = s.lines().collect();
    assert!(lines[0].starts_with("file\tn_seqs\ttotal_bp\tgc_pct"));
    let cols: Vec<&str> = lines[1].split('\t').collect();
    assert_eq!(&cols[1..3], &["4", "65"]);
    assert_eq!(cols[13], "8"); // contig N50 over 16, 9, 8, 8, 8, 8
    assert_eq!(cols[15], "2"); // gaps
    assert_eq!(ok(&["gaps", p(&f)]), "s1\t8\t12\t4\ns1dup\t8\t12\t4\n");
    assert!(ok(&["gc", p(&f)]).starts_with("s1\t0.5625\n"));
    assert!(ok(&["comp", p(&f)]).contains("s1\t20\t4\t4\t5\t3\t4\t0\t56.25\t30.00\n"));
}

#[test]
fn extract_modes_agree() {
    let (d, f) = fixture("extract");
    let want = ">s2:2-5\nTTTG\n>s1\nACGTACGTNNNNacgtac\nGG\n";
    assert_eq!(ok(&["extract", p(&f), "s2:2-5", "s1"]), want);
    ok(&["faidx", p(&f)]);
    assert_eq!(
        fs::read_to_string(d.join("t.fa.fai")).unwrap(),
        "s1\t20\t14\t18\t19\ns2\t16\t40\t16\t17\ns3\t9\t67\t9\t10\ns1dup\t20\t94\t20\t21\n"
    );
    // indexed: same answer, width from the index
    assert_eq!(ok(&["extract", p(&f), "s2:2-5", "s1"]), want);
    assert_eq!(ok(&["faidx", p(&f), "s2:2-5", "s1"]), want);
    assert_eq!(ok(&["extract", "--rc", p(&f), "s3"]), ">s3/rc\nTTAGGCCAT\n");
    let bed = d.join("r.bed");
    fs::write(&bed, "s2\t0\t4\tfirst4\t0\t-\n").unwrap();
    assert_eq!(
        ok(&["extract", "-N", "-b", p(&bed), p(&f)]),
        ">first4/rc\nAAAA\n"
    );
    assert_eq!(
        ok(&["extract", "-r", "1-2", "-w", "0", p(&f)])
            .lines()
            .count(),
        8
    );
    let (_, err, success) = run(&["extract", p(&f), "nope"]);
    assert!(!success && err.contains("nope"));
}

#[test]
fn selection() {
    let (d, f) = fixture("grep");
    assert_eq!(ok(&["grep", "-p", "s3", p(&f)]), ">s3 third\nATGGCCTAA\n");
    assert_eq!(ok(&["grep", "-c", "-r", "^s1", p(&f)]), "2\n");
    assert_eq!(
        ok(&["grep", "-v", "-r", "s1", p(&f)]).matches('>').count(),
        2
    );
    let ids = d.join("ids");
    fs::write(&ids, ">s2 x\ns3\n").unwrap();
    assert_eq!(
        ok(&["filter", "-f", p(&ids), p(&f)]).matches('>').count(),
        2
    );
    assert_eq!(
        ok(&["regex", "-r", "third", p(&f)]),
        ">s3 third\nATGGCCTAA\n"
    );
    assert_eq!(
        ok(&["head", "-n", "1", "-w", "0", p(&f)]),
        ">s1 first seq\nACGTACGTNNNNacgtacGG\n"
    );
}

#[test]
fn transforms() {
    let (_d, f) = fixture("seq");
    assert_eq!(
        ok(&["seq", "-m", "17", "-i", "-w", "0", p(&f)]),
        ">s1\nACGTACGTNNNNacgtacGG\n>s1dup\nACGTACGTNNNNacgtacGG\n"
    );
    // reverse complement keeps the input's line width (18)
    assert!(ok(&["reverse", p(&f)]).starts_with(">s1 first seq\nCCgtacgtNNNNACGTAC\nGT\n"));
    assert!(ok(&["seq", "-u", p(&f)]).contains("NNNNACGTAC\nGG\n"));
    assert!(ok(&["translate", "-x", p(&f)]).contains(">s3 third\nMA\n"));
    assert!(ok(&["translate", "-f", "6", p(&f)]).contains(">s3_frame=-1 third\nLGH\n"));
    assert!(ok(&["trans", p(&f)]).contains("_frame=-3"));
    assert!(ok(&["rename", "-N", "-p", "c", "-i", p(&f)]).starts_with(">c1\nACGT"));
    assert!(ok(&["min", p(&f)]).contains(">s2\nAAAATTTTGGGGCCCC\n"));
}

#[test]
fn reorder_and_split() {
    let (d, f) = fixture("reorder");
    let sorted = ok(&["sort", p(&f)]);
    let ids: Vec<&str> = sorted.lines().filter(|l| l.starts_with('>')).collect();
    assert_eq!(
        ids,
        vec![">s1 first seq", ">s1dup dup of s1", ">s2", ">s3 third"]
    );
    let (out, err, success) = run(&["dedup", p(&f)]);
    assert!(success && err.contains("dropped 1"));
    assert_eq!(out.matches('>').count(), 3);
    let m = ok(&["merge", "-p", "2", "-w", "0", p(&f)]);
    assert_eq!(m.lines().nth(1).unwrap().len(), 20 + 16 + 9 + 20 + 3 * 2);
    let a = ok(&["sample", "-n", "2", p(&f)]);
    assert_eq!(
        a,
        ok(&["sample", "-n", "2", p(&f)]),
        "seeded sampling is reproducible"
    );
    assert_eq!(a.matches('>').count(), 2);
    let out = d.join("chunks");
    let (_, err, success) = run(&["split", "-n", "3", "-d", p(&out), p(&f)]);
    assert!(success, "{err}");
    assert!(out.join("t_chunk_0.fa").exists() && out.join("t_chunk_1.fa").exists());
    let (_, _, success) = run(&["split", "-i", "-z", "-d", p(&out), p(&f)]);
    assert!(success && out.join("s3.fa.gz").exists());
}

#[test]
fn motifs() {
    let (_d, f) = fixture("motif");
    let l = ok(&["locate", "-p", "TTTTG", p(&f)]);
    assert_eq!(l, "s2\t0\t5\tTTTTG\t.\t+\ns2\t11\t16\tTTTTG\t.\t-\n");
    let c = ok(&["locate", "-c", "-p", "CAAAA", p(&f)]);
    assert!(c.contains("s2\tCAAAA\t2\n")); // + at 11, and TTTTG on -
                                           // counts name the file for several files or -H, as len and gc do
    let (_d2, g) = fixture("motif2");
    let two = ok(&["locate", "-c", "-p", "CAAAA", p(&f), p(&g)]);
    assert!(two.contains(&format!("{}\ts2\tCAAAA\t2\n", p(&f))));
    assert!(two.contains(&format!("{}\ts2\tCAAAA\t2\n", p(&g))));
    let h = ok(&["locate", "-c", "-H", "-p", "CAAAA", p(&f)]);
    assert!(h.starts_with(&format!("{}\ts1\tCAAAA\t", p(&f))));
    // BED keeps its columns; -H needs -c
    assert!(ok(&["locate", "-p", "TTTTG", p(&f), p(&g)]).starts_with("s2\t0\t5\t"));
    assert!(!run(&["locate", "-H", "-p", "TTTTG", p(&f)]).2);
    let minus = ok(&["locate", "-p", "TTTTG", "-s", "-", p(&f)]);
    assert_eq!(minus, "s2\t11\t16\tTTTTG\t.\t-\n");
    assert!(ok(&["skew", "-w", "5", p(&f)]).lines().count() > 4);
    assert!(ok(&[
        "telomere",
        "-m",
        "ACGT",
        "-w",
        "8",
        "--min-repeats",
        "1",
        p(&f)
    ])
    .contains("s1\tACGT\t2\tACGT\t1\n"));
}

#[test]
fn fastq_input() {
    let d = dir("fq");
    let fq = d.join("r.fq");
    fs::write(&fq, "@r1 x\nACGTN\n+\nIIIII\n@r2\nGG\n+\nII\n").unwrap();
    assert_eq!(ok(&["len", p(&fq)]), "r1\t5\nr2\t2\n");
    // record commands keep FASTQ; seq -a converts
    assert_eq!(ok(&["seq", "-a", p(&fq)]), ">r1 x\nACGTN\n>r2\nGG\n");
    assert_eq!(
        ok(&["seq", p(&fq)]),
        "@r1 x\nACGTN\n+\nIIIII\n@r2\nGG\n+\nII\n"
    );
    assert_eq!(ok(&["grep", "-p", "r2", p(&fq)]), "@r2\nGG\n+\nII\n");
    assert_eq!(
        ok(&["seq", "-r", "-i", p(&fq)]),
        "@r1\nNACGT\n+\nIIIII\n@r2\nCC\n+\nII\n"
    );
    assert_eq!(
        ok(&["sort", "-r", p(&fq)]),
        "@r2\nGG\n+\nII\n@r1 x\nACGTN\n+\nIIIII\n"
    );
    assert_eq!(
        ok(&["rename", "-p", "a_", p(&fq)]),
        "@a_r1 x\nACGTN\n+\nIIIII\n@a_r2\nGG\n+\nII\n"
    );
    fs::write(&fq, "@r1\nACGTN\n+\nABCDE\n").unwrap();
    assert_eq!(
        ok(&["extract", "-r", "2-3", p(&fq)]),
        "@r1:2-3\nCG\n+\nBC\n"
    );
    assert_eq!(
        ok(&["extract", "-i", p(&fq), "r1:1-2"]),
        "@r1:1-2/rc\nGT\n+\nBA\n"
    );
}

#[test]
fn bad_input_is_an_error() {
    let d = dir("bad");
    let f = d.join("x.txt");
    fs::write(&f, "hello\n").unwrap();
    let (_, err, success) = run(&["len", p(&f)]);
    assert!(!success && err.contains("does not look like FASTA"));
}

#[test]
fn review_regressions() {
    let d = dir("regress");
    // seq -g: length filters apply after gaps are removed
    let aln = d.join("aln.fa");
    fs::write(&aln, ">a\nAC--GT--\n>b\nACGTAC\n").unwrap();
    assert_eq!(ok(&["seq", "-g", "-m", "6", p(&aln)]), ">b\nACGTAC\n");
    // NAME:POS that is also a full name: refuse on both paths, like samtools
    let amb = d.join("amb.fa");
    fs::write(&amb, ">a\nACGTAC\n>a:2\nTTTTTT\n").unwrap();
    let (_, err, success) = run(&["extract", p(&amb), "a:2"]);
    assert!(!success && err.contains("ambiguous"), "{err}");
    assert_eq!(ok(&["extract", p(&amb), "{a:2}"]), ">a:2\nTTTTTT\n");
    assert_eq!(ok(&["extract", p(&amb), "{a}:2-3"]), ">a:2-3\nCG\n");
    ok(&["faidx", p(&amb)]);
    let (_, err, success) = run(&["extract", p(&amb), "a:2"]);
    assert!(!success && err.contains("ambiguous"), "{err}");
    // split -i never overwrites a renamed file
    let dup = d.join("dup.fa");
    fs::write(&dup, ">a\nA\n>a\nC\n>a_1\nG\n").unwrap();
    let out = d.join("split");
    ok(&["split", "-i", "-d", p(&out), p(&dup)]);
    let n = fs::read_dir(&out).unwrap().count();
    assert_eq!(n, 3);
    // '>' inside a sequence line is not a header
    let gt = d.join("gt.fa");
    fs::write(&gt, ">a\nAC>GT\nTT\n").unwrap();
    assert_eq!(ok(&["len", p(&gt)]), "a\t7\n");
    // a FASTQ index (samtools fqidx, 6 columns) is ignored
    let fq = d.join("q.fq");
    fs::write(&fq, "@r1\nACGT\n+\nIIII\n").unwrap();
    fs::write(d.join("q.fq.fai"), "r1\t4\t4\t4\t5\t14\n").unwrap();
    assert_eq!(ok(&["len", p(&fq)]), "r1\t4\n");
    // truncated FASTQ is an error, not a panic
    let tq = d.join("t.fq");
    fs::write(&tq, "@a\nACGT\n+").unwrap();
    let (_, err, success) = run(&["seq", p(&tq)]);
    assert!(!success && err.contains("truncated"), "{err}");
    // concatenated BGZF (EOF marker mid-file) works with random access
    let (a, b) = (d.join("a.fa.gz"), d.join("b.fa.gz"));
    let fa1 = d.join("1.fa");
    let fa2 = d.join("2.fa");
    fs::write(&fa1, ">x\nACGTACGTAC\n").unwrap();
    fs::write(&fa2, ">y\nTTTTGGGG\n").unwrap();
    ok(&["seq", "-o", p(&a), p(&fa1)]);
    ok(&["seq", "-o", p(&b), p(&fa2)]);
    let cat = d.join("cat.fa.gz");
    let mut bytes = fs::read(&a).unwrap();
    bytes.extend(fs::read(&b).unwrap());
    fs::write(&cat, bytes).unwrap();
    ok(&["faidx", p(&cat)]);
    assert_eq!(ok(&["extract", p(&cat), "y:2-4"]), ">y:2-4\nTTT\n");
    // BED strand '-' plus --rc: every region reverse-complemented
    let bed = d.join("r.bed");
    fs::write(&bed, "x\t0\t4\t.\t0\t-\nx\t0\t4\t.\t0\t+\n").unwrap();
    assert_eq!(
        ok(&["extract", "--rc", "-b", p(&bed), p(&fa1)]),
        ">x:1-4/rc\nACGT\n>x:1-4/rc\nACGT\n"
    );
}

#[test]
fn flanks_ends_and_circular_regions() {
    let d = dir("circ");
    let f = d.join("c.fa");
    // ten bases each: c is circular, AGCT... spans the origin
    fs::write(&f, ">c\nCTTTTTTTAG\n>d desc\nACGTACGTAC\n").unwrap();
    for idx in [false, true] {
        if idx {
            ok(&["faidx", p(&f)]);
        }
        assert_eq!(
            ok(&["extract", "-f", "2", p(&f), "c:4-5"]),
            ">c:2-7\nTTTTTT\n"
        );
        assert_eq!(
            ok(&["extract", "-f", "5", p(&f), "c:2-3"]),
            ">c:1-8\nCTTTTTTT\n"
        );
        assert_eq!(
            ok(&["extract", "-e", "3", p(&f)]),
            ">c:1-3\nCTT\n>c:8-10\nTAG\n>d:1-3\nACG\n>d:8-10\nTAC\n"
        );
        assert_eq!(
            ok(&["extract", "-e", "20", p(&f), "d"]),
            ">d:1-10\nACGTACGTAC\n"
        );
        // across the origin: START after END, or END past the length
        assert_eq!(ok(&["extract", "-c", p(&f), "c:9-2"]), ">c:9-2\nAGCT\n");
        assert_eq!(ok(&["extract", "-c", p(&f), "c:9-12"]), ">c:9-2\nAGCT\n");
        assert_eq!(
            ok(&["extract", "-c", "-f", "1", p(&f), "c:1-1"]),
            ">c:10-2\nGCT\n"
        );
        assert_eq!(
            ok(&["extract", "-c", "-i", p(&f), "c:10-1"]),
            ">c:10-1/rc\nGC\n"
        );
        let bed = d.join("o.bed");
        fs::write(&bed, "c\t8\t2\tori\t0\t+\n").unwrap();
        assert_eq!(
            ok(&["extract", "-c", "-N", "-b", p(&bed), p(&f)]),
            ">ori\nAGCT\n"
        );
    }
    let (_, err, success) = run(&["extract", p(&f), "c:9-2"]);
    assert!(!success && err.contains("--circular"), "{err}");
    let (_, err, success) = run(&["extract", "-e", "3", p(&f), "c:1-5"]);
    assert!(!success && err.contains("names"), "{err}");
}

#[test]
fn rotate_and_circular_locate() {
    let d = dir("rot");
    let f = d.join("c.fa");
    // GAATTC across the origin; its reverse complement is itself
    fs::write(&f, ">c x\nTTCAAACCCGAA\n>e\nCCCC\n").unwrap();
    assert_eq!(ok(&["locate", "-p", "GAATTC", p(&f)]), "");
    assert_eq!(
        ok(&["locate", "--circular", "-p", "GAATTC", p(&f)]),
        "c\t9\t15\tGAATTC\t.\t+\n"
    );
    assert_eq!(
        ok(&["locate", "--circular", "-c", "-p", "GAATTC", p(&f)]),
        "c\tGAATTC\t1\ne\tGAATTC\t0\n"
    );
    assert_eq!(
        ok(&["rotate", "-p", "4", p(&f)]),
        ">c x\nAAACCCGAATTC\n>e\nCCCC\n"
    );
    // the moves go to stderr: alone there (but for warnings) with --quiet
    let (out, err, success) = run(&["--quiet", "rotate", "-m", "GAATTC", "-t", p(&f)]);
    assert!(success);
    assert_eq!(out, ">c x\nGAATTCAAACCC\n>e\nCCCC\n");
    assert!(err.starts_with("c\t10\t+\t12\ne\t1\t+\t4\n"), "{err}");
    assert!(
        err.contains("1 of 2 sequence(s) had no motif match"),
        "{err}"
    );
    // only on the reverse strand: reverse-complemented to read forward
    fs::write(&f, ">c\nAACATGGGTT\n").unwrap();
    assert_eq!(ok(&["rotate", "-m", "CCCATG", p(&f)]), ">c\nAACATGGGTT\n");
    assert_eq!(
        ok(&["rotate", "-b", "-m", "CCCATG", p(&f)]),
        ">c\nCCCATGTTAA\n"
    );
    let starts = d.join("s.tsv");
    fs::write(&starts, "c\t8\t-\n").unwrap();
    assert_eq!(ok(&["rotate", "-f", p(&starts), p(&f)]), ">c\nCCCATGTTAA\n");
}

const GB: &str = "LOCUS       TEST1                     24 bp    DNA     circular PLN 01-JAN-2000
DEFINITION  Test plastid.
ACCESSION   TEST1
VERSION     TEST1.2
FEATURES             Location/Qualifiers
     source          1..24
     CDS             join(22..24,1..6)
                     /gene=\"orfA\"
                     /translation=\"MMK\"
     CDS             complement(7..12)
                     /gene=\"orfB\"
                     /codon_start=1
     tRNA            13..15
                     /product=\"tRNA-Gly\"
ORIGIN
        1 aaatgaccca tgaaaaaaaa aatg
//
";

#[test]
fn genbank_input_and_features() {
    let d = dir("gb");
    let f = d.join("r.gb");
    fs::write(&f, GB).unwrap();
    assert_eq!(
        ok(&["seq", p(&f)]),
        ">TEST1.2 Test plastid\nAAATGACCCATGAAAAAAAAAATG\n"
    );
    assert_eq!(ok(&["len", p(&f)]), "TEST1.2\t24\n");
    let (_, err, success) = run(&["faidx", p(&f)]);
    assert!(!success && err.contains("GenBank"), "{err}");
    assert_eq!(
        ok(&["features", p(&f)]),
        ">TEST1.2_orfA CDS join(22..24,1..6)\nATGAAATGA\n>TEST1.2_orfB CDS complement(7..12)\nCATGGG\n"
    );
    assert_eq!(
        ok(&["features", "-p", p(&f)]),
        ">TEST1.2_orfA CDS join(22..24,1..6)\nMMK\n>TEST1.2_orfB CDS complement(7..12)\nHG\n"
    );
    assert_eq!(
        ok(&["features", "--translate", "-g", "ORFA", p(&f)]),
        ">TEST1.2_orfA CDS join(22..24,1..6)\nMK\n"
    );
    assert_eq!(
        ok(&["features", "-t", "trna", p(&f)]),
        ">TEST1.2_tRNA-Gly tRNA 13..15 tRNA-Gly\nAAA\n"
    );
    let list = ok(&["features", "-t", "all", "-l", p(&f)]);
    assert!(
        list.contains("TEST1.2_orfA\torfA\tCDS\t1\t24\t+\t9\tjoin(22..24,1..6)\t\n"),
        "{list}"
    );
    assert!(
        list.contains("TEST1.2_orfB\torfB\tCDS\t7\t12\t-\t6\tcomplement(7..12)\t\n"),
        "{list}"
    );
    // the library gives what the command writes
    for types in [&["CDS"][..], &["all"]] {
        let opts = mmft::features::Options {
            types: types.iter().map(|t| t.to_string()).collect(),
            ..Default::default()
        };
        let mut args = vec!["features", "-w", "0", "-t", types[0], p(&f)];
        assert_eq!(lib_fasta(p(&f), &opts, false), ok(&args), "{types:?}");
        args.insert(1, "-p");
        assert_eq!(lib_fasta(p(&f), &opts, true), ok(&args), "{types:?} -p");
    }
}

/// `mmft::features::read` written as `mmft features -w 0` (`-p` if
/// `protein`) writes it.
fn lib_fasta(path: &str, opts: &mmft::features::Options, protein: bool) -> String {
    let found = mmft::features::read(path, opts).unwrap();
    let mut s = String::new();
    for f in &found.features {
        let seq = if protein {
            f.protein().unwrap()
        } else {
            f.bases.clone()
        };
        s.push_str(&format!(">{} {}\n", f.id, f.description));
        if !seq.is_empty() {
            s.push_str(&format!("{}\n", String::from_utf8(seq).unwrap()));
        }
    }
    s
}

#[test]
fn wrap_and_flatten() {
    let d = dir("wrap");
    let f = d.join("w.fa");
    fs::write(&f, ">a desc\nACGTA\nCG\r\nTTTTTTTT\n>empty\n>b\nac\n").unwrap();
    assert_eq!(
        ok(&["wrap", "-w", "4", p(&f)]),
        ">a desc\nACGT\nACGT\nTTTT\nTTT\n>empty\n>b\nac\n"
    );
    assert_eq!(
        ok(&["flatten", p(&f)]),
        ">a desc\nACGTACGTTTTTTTT\n>empty\n>b\nac\n"
    );
    assert_eq!(ok(&["unwrap", p(&f)]), ok(&["wrap", "-w", "0", p(&f)]));
    let long = format!(">x\n{}\n", "A".repeat(150));
    fs::write(&f, &long).unwrap();
    assert_eq!(
        ok(&["wrap", p(&f)]),
        format!(
            ">x\n{}\n{}\n{}\n",
            "A".repeat(60),
            "A".repeat(60),
            "A".repeat(30)
        )
    );
    let fq = d.join("r.fq");
    fs::write(&fq, "@r\nACGTACGT\n+\nIIIIIIII\n").unwrap();
    assert_eq!(
        ok(&["wrap", "-w", "3", p(&fq)]),
        "@r\nACGTACGT\n+\nIIIIIIII\n"
    );
}

#[test]
fn windows_and_strand_marks() {
    let d = dir("windows");
    let f = d.join("w.fa");
    fs::write(&f, ">a x\nACGTA\nCGTAC\n>b\nGGGCCC\n>e\n").unwrap();
    // overlapping; the last window of each sequence ends at its end
    assert_eq!(
        ok(&["windows", "-W", "4", "-s", "3", "-w", "0", p(&f)]),
        ">a:1-4\nACGT\n>a:4-7\nTACG\n>a:7-10\nGTAC\n>b:1-4\nGGGC\n>b:4-6\nCCC\n"
    );
    assert_eq!(
        ok(&["sliding", "-W", "4", "-s", "3", "-F", "-w", "0", p(&f)]),
        ">a:1-4\nACGT\n>a:4-7\nTACG\n>a:7-10\nGTAC\n>b:1-4\nGGGC\n"
    );
    // BED, and circular windows that extract -c reads back
    assert_eq!(
        ok(&["windows", "-W", "4", "--bed", p(&f)]),
        "a\t0\t4\na\t4\t8\na\t8\t10\nb\t0\t4\nb\t4\t6\n"
    );
    let bed = d.join("w.bed");
    fs::write(
        &bed,
        ok(&["windows", "-W", "4", "-s", "3", "-c", "--bed", p(&f)]),
    )
    .unwrap();
    assert!(fs::read_to_string(&bed).unwrap().ends_with("b\t3\t7\n"));
    let circ = ok(&["windows", "-W", "4", "-s", "3", "-c", "-w", "0", p(&f)]);
    assert!(circ.ends_with(">a:10-3\nCACG\n>b:1-4\nGGGC\n>b:4-1\nCCCG\n"));
    assert_eq!(
        ok(&["extract", "-c", "-w", "0", "-b", p(&bed), p(&f)]),
        circ
    );
    // FASTQ in, FASTQ out
    let (out, _, success) = run_stdin(
        &["windows", "-W", "3", "-s", "2"],
        Some(b"@r\nACGTA\n+\nABCDE\n"),
    );
    assert!(success);
    assert_eq!(out, "@r:1-3\nACG\n+\nABC\n@r:3-5\nGTA\n+\nCDE\n");
    // the strand mark on extracted pieces
    fs::write(&bed, "a\t0\t3\tm\t0\t-\na\t0\t3\tp\t0\t+\n").unwrap();
    let names = |mark: &str| -> String {
        ok(&["extract", "-N", "--mark-strand", mark, "-b", p(&bed), p(&f)])
            .lines()
            .filter(|l| l.starts_with('>'))
            .collect::<Vec<_>>()
            .join(" ")
    };
    assert_eq!(names("rc"), ">m/rc >p");
    assert_eq!(names("no"), ">m >p");
    assert_eq!(names("sign"), ">m(-) >p(+)");
    assert_eq!(
        ok(&["faidx", "-i", "--mark-strand", "no", p(&f), "a:1-3"]),
        ">a:1-3\nCGT\n"
    );
}

#[test]
fn mask_and_dust() {
    let (d, f) = fixture("mask");
    let bed = d.join("m.bed");
    fs::write(&bed, "s1\t2\t6\ns2\t0\t3\ns2\t14\t20\nnope\t0\t1\n").unwrap();
    let (out, err, success) = run(&["mask", "-b", p(&bed), p(&f)]);
    assert!(success);
    assert_eq!(
        out,
        ">s1 first seq\nACgtacGTNNNNacgtac\nGG\n>s2\ntttTGGGGCCCCAAaa\n>s3 third\nATGGCCTAA\n>s1dup dup of s1\nACGTACGTNNNNacgtacGG\n"
    );
    assert!(err.contains("1 BED region(s) run past") && err.contains("1 sequence(s) in the BED"));
    let hard = ok(&["mask", "-b", p(&bed), "--hard", "-w", "0", p(&f)]);
    assert!(hard.starts_with(">s1 first seq\nACNNNNGTNNNNacgtacGG\n>s2\nNNNTGGGGCCCCAANN\n"));
    let inv = ok(&["mask", "-v", "-b", p(&bed), "--char", "x", p(&f)]);
    assert!(inv.starts_with(
        ">s1 first seq\nxxGTACxxxxxxxxxxxx\nxx\n>s2\nTTTxxxxxxxxxxxAA\n>s3 third\nxxxxxxxxx\n"
    ));
    assert_eq!(
        ok(&["mask", "--lower", "--hard", p(&f)]).lines().nth(1),
        Some("ACGTACGTNNNNNNNNNN")
    );
    assert!(!run(&["mask", "--lower", p(&f)]).2);
    // DUST: BED, and soft/hard masking that keeps the line layout
    let s = b"ACGTTGCAAGCTAGCTAGGATCGATCGTAGCTAGCTAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAACGATCGTAGCTAGCTAGCATCGATCGTAGCTAGCTAGCTAG";
    let wrap = |s: &[u8]| -> String {
        s.chunks(10)
            .map(|c| String::from_utf8(c.to_vec()).unwrap() + "\n")
            .collect()
    };
    let lc = d.join("lc.fa");
    fs::write(&lc, format!(">a\n{}>b\n{}\n", wrap(s), "c".repeat(100))).unwrap();
    assert_eq!(ok(&["dust", p(&lc)]), "a\t36\t96\nb\t0\t100\n");
    let mut m = s.to_vec();
    m[36..96].make_ascii_lowercase();
    let soft = ok(&["dust", "-m", p(&lc)]);
    assert_eq!(soft, format!(">a\n{}>b\n{}\n", wrap(&m), "c".repeat(100)));
    assert_eq!(ok(&["-j", "1", "dust", "-m", p(&lc)]), soft);
    let bedf = d.join("d.bed");
    fs::write(&bedf, ok(&["dust", p(&lc)])).unwrap();
    assert_eq!(ok(&["mask", "-b", p(&bedf), p(&lc)]), soft);
    assert!(
        ok(&["dust", "--hard", "-w", "0", p(&lc)]).ends_with(&format!("\n{}\n", "N".repeat(100)))
    );
    // FASTQ: qualities kept
    let (out, _, success) = run_stdin(
        &["dust", "-m", "--hard"],
        Some(format!("@r\n{}CGTTAG\n+\n{}\n", "A".repeat(40), "I".repeat(46)).as_bytes()),
    );
    assert!(success);
    assert_eq!(
        out,
        format!("@r\n{}CGTTAG\n+\n{}\n", "N".repeat(40), "I".repeat(46))
    );
    assert!(!run(&["dust", "-W", "2", p(&lc)]).2);
}

/// FASTQ reports read chunks in parallel: they must match a count by hand,
/// from a file, BGZF and stdin, with quality lines starting with '@'.
#[test]
fn fastq_reports_in_chunks() {
    let d = dir("fqchunks");
    let fq = d.join("r.fq");
    let mut text = String::new();
    let (mut lens, mut n_total) = (String::new(), 0usize);
    let (mut fasta, mut picked) = (String::new(), String::new());
    for i in 0..40_000usize {
        let n = 50 + i % 151;
        let s: String = (0..n)
            .map(|k| ['A', 'C', 'G', 'T', 'N'][(i * 7 + k * 3) % 5])
            .collect();
        let q: String = (0..n).map(|k| if k % 7 == 0 { '@' } else { '+' }).collect();
        let rec = format!("@read{i} x\n{s}\n+\n{q}\n");
        if i == 5 || i == 39_990 {
            picked += &rec;
        }
        text += &rec;
        fasta += &format!(">read{i}\n{s}\n");
        lens += &format!("read{i}\t{n}\n");
        n_total += n;
    }
    fs::write(&fq, &text).unwrap();
    let gz = d.join("r.fq.gz");
    ok(&["seq", "-o", p(&gz), p(&fq)]);
    for j in ["1", "4"] {
        assert_eq!(ok(&["-j", j, "len", "--no-index", p(&fq)]), lens);
        assert_eq!(ok(&["-j", j, "len", "--no-index", p(&gz)]), lens);
        let (out, _, success) = run_stdin(&["-j", j, "len"], Some(text.as_bytes()));
        assert!(success);
        assert_eq!(out, lens);
        let num = ok(&["-j", j, "num", p(&fq)]);
        assert!(num.contains(&format!("\t40000\t{n_total}")), "{num}");
        // record commands read FASTQ in chunks too
        for f in [p(&fq), p(&gz)] {
            assert_eq!(ok(&["-j", j, "seq", "-a", "-i", "-w", "0", f]), fasta);
            assert_eq!(ok(&["-j", j, "grep", "-p", "read39990,read5", f]), picked);
            assert_eq!(
                ok(&["-j", j, "grep", "-c", "-r", "read1[0-9]* ", f]),
                "11111\n"
            );
            assert_eq!(ok(&["-j", j, "seq", f]), text);
        }
        let (out, _, success) = run_stdin(
            &["-j", j, "seq", "-a", "-i", "-w", "0"],
            Some(text.as_bytes()),
        );
        assert!(success && out == fasta);
    }
    // a malformed record far into the file is still an error
    fs::write(&fq, text.clone() + "@bad\nACGT\n+\nIII\n").unwrap();
    assert!(!run(&["len", p(&fq)]).2);
}

#[test]
fn contigs_and_regex_rename() {
    let d = dir("contigs");
    let f = d.join("c.fa");
    fs::write(&f, ">a x\nNNACGT\nNACGNN\nNNTT\n>b\nACGT\n>c\nNNN\n").unwrap();
    assert_eq!(
        ok(&["contigs", p(&f)]),
        ">a:3-6\nACGT\n>a:8-10\nACG\n>a:15-16\nTT\n>b:1-4\nACGT\n"
    );
    assert_eq!(
        ok(&["cutN", "-g", "2", "-w", "0", p(&f)]),
        ">a:3-10\nACGTNACG\n>a:15-16\nTT\n>b:1-4\nACGT\n"
    );
    assert_eq!(
        ok(&["contigs", "-m", "3", "--bed", p(&f)]),
        "a\t2\t6\na\t7\t10\nb\t0\t4\n"
    );
    let (out, _, success) = run_stdin(&["contigs"], Some(b"@r\nACNNGT\n+\nABCDEF\n"));
    assert!(success);
    assert_eq!(out, "@r:1-2\nAC\n+\nAB\n@r:5-6\nGT\n+\nEF\n");
    let r = d.join("r.fa");
    fs::write(&r, ">s1 first|x\nACGT\n>s2|y z\nGG\n").unwrap();
    assert_eq!(
        ok(&["rename", "-e", ".*", "-r", "mito", p(&r)]),
        ">mito\nACGT\n>mito\nGG\n"
    );
    assert_eq!(
        ok(&["rename", "-e", "\\|.*", "-r", "", p(&r)]),
        ">s1 first\nACGT\n>s2\nGG\n"
    );
    assert_eq!(
        ok(&[
            "rename",
            "-e",
            "^(s)(\\d)",
            "-r",
            "${2}_$1{nr}",
            "-i",
            p(&r)
        ]),
        ">1_s1\nACGT\n>2_s2|y\nGG\n"
    );
    assert_eq!(
        ok(&["rename", "-e", "\\|", "-r", "_", "-p", "p_", p(&r)]),
        ">p_s1 first_x\nACGT\n>p_s2_y z\nGG\n"
    );
    assert!(!run(&["rename", "-e", "x", p(&r)]).2);
}

/// `sample` and `dedup` give the same records on any thread count: FASTQ
/// in parallel chunks (plain and BGZF), and memory-mapped FASTA a 4 MiB
/// chunk per worker, with records (and duplicates) across chunk edges.
#[test]
fn sample_and_dedup_any_threads() {
    let d = dir("sampdedup");
    let (fa, fq) = (d.join("r.fa"), d.join("r.fq"));
    let (mut a, mut q) = (String::new(), String::new());
    for i in 0..60_000usize {
        // every 7th record repeats an earlier one's sequence (or its
        // reverse complement); every 11th an earlier ID
        let src = if i % 7 == 3 { i / 2 } else { i };
        let n = 20 + (src * 13) % 140;
        let mut s: String = (0..n)
            .map(|k| ['A', 'C', 'G', 'T'][(src * 5 + k * k) % 4])
            .collect();
        if i % 14 == 3 {
            s = s
                .chars()
                .rev()
                .map(|c| match c {
                    'A' => 'T',
                    'C' => 'G',
                    'G' => 'C',
                    _ => 'A',
                })
                .collect();
        }
        let id = if i % 11 == 5 { i / 3 } else { i };
        let wrapped: Vec<&str> = s
            .as_bytes()
            .chunks(60)
            .map(|c| std::str::from_utf8(c).unwrap())
            .collect();
        a += &format!(">r{id} n{i}\n{}\n", wrapped.join("\n"));
        q += &format!("@r{id} n{i}\n{s}\n+\n{}\n", "I".repeat(n));
    }
    fs::write(&fa, &a).unwrap();
    fs::write(&fq, &q).unwrap();
    assert!(a.len() > 4 << 20 && q.len() > 4 << 20, "several chunks");
    let gz = d.join("r.fq.gz");
    ok(&["seq", "-o", p(&gz), p(&fq)]);
    for args in [
        &["sample", "-p", "0.3"][..],
        &["sample", "-p", "0.3", "-w", "50"],
        &["sample", "-n", "500"],
        &["dedup"],
        &["dedup", "-n"],
        &["dedup", "-b"],
        &["dedup", "-w", "0"],
    ] {
        for f in [&fa, &fq, &gz] {
            let one = ok(&[&["-j", "1"], args, &[p(f)]].concat());
            let four = ok(&[&["-j", "4"], args, &[p(f)]].concat());
            assert!(one == four, "{args:?} on {}", f.display());
            assert!(!one.is_empty());
        }
    }
    // duplicates were found, and dropped the same way
    let n = |s: String| s.lines().filter(|l| l.starts_with('>')).count();
    assert!(n(ok(&["dedup", p(&fa)])) < 60_000);
    assert!(n(ok(&["dedup", "-b", p(&fa)])) < n(ok(&["dedup", p(&fa)])));
    assert!(n(ok(&["dedup", "-n", p(&fa)])) < 60_000);
}

#[test]
fn agp_writes_builds_and_checks() {
    let d = dir("agp");
    let (asm, ctg, agp) = (d.join("asm.fa"), d.join("ctg.fa"), d.join("asm.agp"));
    // a 12-N gap, a 3-N run (too short: stays in its contig), a 100-N gap
    let s1 = format!(
        "ACGTACGTAC{}GGGNNNTTTA{}CCCCAAAAGG",
        "N".repeat(12),
        "N".repeat(100)
    );
    fs::write(&asm, format!(">s1 desc\n{s1}\n>s2\nTTTTGGGG\n")).unwrap();
    let text = ok(&[
        "agp",
        "-u",
        "-e",
        "proximity_ligation",
        "--contigs",
        p(&ctg),
        p(&asm),
    ]);
    let e = "scaffold\tyes\tproximity_ligation";
    assert_eq!(
        text,
        format!(
            "##agp-version 2.1\n\
             s1\t1\t10\t1\tW\ts1:1-10\t1\t10\t+\n\
             s1\t11\t22\t2\tN\t12\t{e}\n\
             s1\t23\t32\t3\tW\ts1:23-32\t1\t10\t+\n\
             s1\t33\t132\t4\tU\t100\t{e}\n\
             s1\t133\t142\t5\tW\ts1:133-142\t1\t10\t+\n\
             s2\t1\t8\t1\tW\ts2:1-8\t1\t8\t+\n"
        )
    );
    // the contigs are what `contigs` would name them
    assert_eq!(
        fs::read_to_string(&ctg).unwrap(),
        ">s1:1-10\nACGTACGTAC\n>s1:23-32\nGGGNNNTTTA\n>s1:133-142\nCCCCAAAAGG\n>s2:1-8\nTTTTGGGG\n"
    );
    // without -u the 100-N run is an N gap
    assert!(ok(&["agp", p(&asm)]).contains("\tN\t100\tscaffold\tyes\tpaired-ends\n"));
    fs::write(&agp, &text).unwrap();
    // built back: the same sequences, headers the object names
    let back = format!(">s1\n{s1}\n>s2\nTTTTGGGG\n");
    assert_eq!(ok(&["agp", "-b", p(&agp), p(&ctg)]), back);
    ok(&["faidx", p(&ctg)]);
    assert_eq!(ok(&["agp", "-b", p(&agp), p(&ctg)]), back); // through the .fai
    assert_eq!(ok(&["agp", "-c", p(&agp), p(&asm), p(&ctg)]), "");
    // a minus component, and ? as +
    let rc = d.join("rc.agp");
    fs::write(
        &rc,
        "x\t1\t4\t1\tW\ts1:1-10\t2\t5\t-\n\
         x\t5\t14\t2\tN\t10\tscaffold\tyes\tmap\n\
         x\t15\t16\t3\tW\ts2:1-8\t7\t8\t?\n",
    )
    .unwrap();
    assert_eq!(
        ok(&["agp", "-b", p(&rc), p(&ctg)]),
        format!(">x\nTACG{}GG\n", "N".repeat(10))
    );
    // a broken AGP: problems by line, exit 1; -b refuses it
    let bad = d.join("bad.agp");
    fs::write(&bad, text.replace("s1\t23\t32\t3", "s1\t24\t32\t3")).unwrap();
    let (out, err, success) = run(&["agp", "-c", p(&bad), p(&asm)]);
    assert!(!success && err.contains("problem"), "{err}");
    assert!(
        out.contains(&format!("{}:4: starts at 24", p(&bad))),
        "{out}"
    );
    assert!(!run(&["agp", "-b", p(&bad), p(&ctg)]).2);
    // the FASTA disagreeing: a base where a gap should be, a changed base
    let asm2 = d.join("asm2.fa");
    let s1b = s1.replacen('N', "A", 1);
    fs::write(&asm2, format!(">s1\n{s1b}\n>s2\nTTTTGGGA\n")).unwrap();
    let (out, _, success) = run(&["agp", "-c", p(&agp), p(&asm2), p(&ctg)]);
    assert!(!success);
    assert!(out.contains(":3: gap s1:11-22 isn't all N"), "{out}");
    assert!(
        out.contains(":7: component s2:1-8:1-8 (+) differs"),
        "{out}"
    );
    // Ns at an end: a gap line and a warning; --contigs needs files
    let (out, err, _) = run_stdin(&["agp"], Some(b">t\nNNNNNNNNNNNNACGT\n"));
    assert!(out.ends_with(
        "t\t1\t12\t1\tN\t12\tscaffold\tyes\tpaired-ends\nt\t13\t16\t2\tW\tt:13-16\t1\t4\t+\n"
    ));
    assert!(err.contains("t starts with 12 Ns"), "{err}");
    assert!(!run_stdin(&["agp", "--contigs", p(&ctg)], Some(b">t\nA\n")).2);
}

#[test]
fn fastq_quality_stats() {
    let d = dir("fqstats");
    let fq = d.join("q.fq");
    // seqkit stats -a: Q20 75.00, Q30 25.00, AvgQual 15.19
    fs::write(
        &fq,
        "@a\nACGTACGTAC\n+\n5555555555\n@b\nACGTACGTAC\n+\n?????+++++\n",
    )
    .unwrap();
    let t = ok(&["stats", "-T", p(&fq)]);
    let row = |k: &str| {
        t.lines()
            .find_map(|l| l.strip_prefix(&format!("{k}\t")).map(str::to_string))
            .unwrap()
    };
    assert_eq!(
        (row("q20_pct"), row("q30_pct"), row("mean_qual")),
        ("75.00".into(), "25.00".into(), "15.19".into())
    );
    // the same from a stream, and NA for FASTA
    let (o, _, _) = run_stdin(&["stats", "-T"], Some(&fs::read(&fq).unwrap()));
    assert!(o.contains("mean_qual\t15.19\n"));
    let fa = d.join("a.fa");
    fs::write(&fa, ">a\nACGT\n").unwrap();
    let s = ok(&["stats", p(&fa)]);
    let (head, row) = s.split_once('\n').unwrap();
    assert!(head.ends_with("\tq20_pct\tq30_pct\tmean_qual"));
    assert!(row.ends_with("\tNA\tNA\tNA\n"));
}

#[test]
fn quality_filter_and_trim() {
    let d = dir("qtrim");
    let fq = d.join("q.fq");
    // means: a 5.01 (I and #), b 40, c of 150 bases all Q37, e no bases (0)
    let c = format!("@c\n{}\n+\n{}\n", "A".repeat(150), "F".repeat(150));
    fs::write(
        &fq,
        format!("@a\nAC\n+\nI#\n@b\nACGT\n+\nIIII\n{c}@e\n\n+\n\n"),
    )
    .unwrap();
    let ids = |s: String| {
        s.lines()
            .step_by(4)
            .map(|l| l[1..].to_string())
            .collect::<Vec<_>>()
            .join(",")
    };
    assert_eq!(ids(ok(&["seq", "-Q", "5", p(&fq)])), "a,b,c");
    assert_eq!(ids(ok(&["seq", "-Q", "6", p(&fq)])), "b,c");
    assert_eq!(ids(ok(&["seq", "-Q", "37", p(&fq)])), "b,c"); // seqkit drops c
    assert_eq!(ids(ok(&["seq", "-Q", "0", p(&fq)])), "a,b,c,e");
    let fa = d.join("a.fa");
    fs::write(&fa, ">a\nACGTACGT\nACGT\n").unwrap();
    let (_, err, good) = run(&["seq", "-Q", "20", p(&fa)]);
    assert!(!good && err.contains("needs FASTQ"));
    // trim: cutadapt's example, qualities 42 40 26 27 8 7 11 4 2 3 at 10
    let q: String = [42u8, 40, 26, 27, 8, 7, 11, 4, 2, 3]
        .iter()
        .map(|&x| (x + 33) as char)
        .collect();
    fs::write(&fq, format!("@r x\nACGTACGTAC\n+\n{q}\n@s\nAC\n+\n##\n")).unwrap();
    assert_eq!(
        ok(&["trim", "-q", "10", p(&fq)]),
        format!("@r x\nACGT\n+\n{}\n@s\n\n+\n\n", &q[..4])
    );
    // fixed cuts first, then quality, then length
    assert_eq!(
        ok(&["trim", "-b", "1", "-e", "1", "-q", "10", "-m", "2", p(&fq)]),
        format!("@r x\nCGT\n+\n{}\n", &q[1..4])
    );
    // both ends: Q2 and Q20 before Q40s go at 30
    let f2 = d.join("f.fq");
    fs::write(&f2, "@t\nACGTAC\n+\n#5IIII\n").unwrap();
    assert_eq!(ok(&["trim", "-q", "30,10", p(&f2)]), "@t\nGTAC\n+\nIIII\n");
    // FASTA: fixed cuts only, keeping the line width
    assert_eq!(
        ok(&["trim", "-b", "2", "-e", "1", p(&fa)]),
        ">a\nGTACGTAC\nG\n"
    );
    assert!(!run(&["trim", "-q", "20", p(&fa)]).2);
    assert!(!run(&["trim", "-q", "1,2,3", p(&fq)]).2);
    assert!(!run(&["trim", p(&fq)]).2);
}

#[test]
fn interleaved_pairs() {
    let d = dir("pairs");
    let (r1, r2) = (d.join("r1.fq"), d.join("r2.fq"));
    fs::write(
        &r1,
        "@p1/1 a\nACGTAC\n+\nIIIIII\n@p2/1\nACGT\n+\n####\n@p3 1:N\nGG\n+\nII\n",
    )
    .unwrap();
    fs::write(
        &r2,
        "@p1/2 b\nTTTT\n+\nIIII\n@p2/2\nCCCC\n+\nIIII\n@p3 2:N\nCC\n+\nII\n",
    )
    .unwrap();
    let il = d.join("il.fq");
    ok(&["interleave", "-o", p(&il), p(&r1), p(&r2)]);
    let t = fs::read_to_string(&il).unwrap();
    assert!(t.starts_with("@p1/1 a\nACGTAC\n+\nIIIIII\n@p1/2 b\nTTTT\n"));
    // back again, plain and BGZF
    let (o1, o2) = (d.join("o1.fq"), d.join("o2.fq.gz"));
    ok(&["deinterleave", "-1", p(&o1), "-2", p(&o2), p(&il)]);
    assert_eq!(fs::read(&o1).unwrap(), fs::read(&r1).unwrap());
    assert_eq!(fs::read(&o2).unwrap()[..4], [0x1f, 0x8b, 8, 4]);
    assert_eq!(ok(&["seq", p(&o2)]), fs::read_to_string(&r2).unwrap());
    // a pair goes only if both mates pass; grep takes either, by mate key
    let ids = |s: String| {
        s.lines()
            .step_by(4)
            .map(|l| l[1..].split(' ').next().unwrap().to_string())
            .collect::<Vec<_>>()
            .join(",")
    };
    let on = |args: &[&str]| ok(&[args, &[p(&il)]].concat());
    let p12 = "p1/1,p1/2,p2/1,p2/2";
    assert_eq!(ids(on(&["seq", "--pairs", "-m", "4"])), p12);
    assert_eq!(ids(on(&["seq", "--pairs", "-Q", "20"])), "p1/1,p1/2,p3,p3");
    assert_eq!(ids(on(&["grep", "--pairs", "-p", "p2"])), "p2/1,p2/2");
    assert_eq!(ids(on(&["grep", "--pairs", "-p", "p2/2"])), "p2/1,p2/2");
    assert_eq!(on(&["grep", "--pairs", "-c", "-v", "-p", "p2"]), "2\n");
    assert_eq!(ids(on(&["head", "--pairs", "-n", "2"])), p12);
    assert_eq!(ids(on(&["sample", "--pairs", "-n", "5"])), ids(t.clone()));
    let trimmed = on(&["trim", "--pairs", "-q", "20", "-m", "3"]);
    assert_eq!(trimmed.lines().count(), 8);
    // not mates, an odd count, unequal files: errors
    let (_, err, good) = run(&["seq", "--pairs", p(&r1)]);
    assert!(!good && err.contains("not mates"), "{err}");
    let odd = &t[..t.rfind("@p3 2:N").unwrap()];
    let (_, err, good) = run_stdin(&["seq", "--pairs"], Some(odd.as_bytes()));
    assert!(!good && err.contains("odd number"), "{err}");
    fs::write(&r2, "@p1/2 b\nTTTT\n+\nIIII\n").unwrap();
    let (_, err, good) = run(&["interleave", p(&r1), p(&r2)]);
    assert!(!good && err.contains("ended after 1 records"), "{err}");
    let mut both = vec!["deinterleave", "-1", p(&o1), "-2", p(&o2)];
    both.extend(["-o", p(&il), p(&il)]);
    assert!(!run(&both).2);
}

#[test]
fn pairs_across_chunks_any_threads() {
    // more than a 4 MiB chunk, so pairs are cut between chunks
    let d = dir("pairschunks");
    let il = d.join("il.fq");
    let mut t = String::new();
    let (mut x, a, c) = (7u64, 6364136223846793005u64, 1442695040888963407u64);
    for i in 0..30_000 {
        for m in 1..=2 {
            x = x.wrapping_mul(a).wrapping_add(c);
            let n = 40 + (x >> 59) as usize * 8;
            // Q15 to Q40, so some reads pass -Q 24 and some don't
            let q: String = (0..n)
                .map(|k| (33 + 15 + ((x >> (k % 50)) % 26) as u8) as char)
                .collect();
            let s = &"ACGT".repeat(n / 4 + 1)[..n];
            t += &format!("@r{i}/{m} c\n{s}\n+\n{q}\n");
        }
    }
    fs::write(&il, &t).unwrap();
    assert!(t.len() > 4 << 20);
    for args in [
        &["seq", "--pairs", "-Q", "24", "-m", "60"][..],
        &["grep", "--pairs", "-r", "r[0-9]*7/"],
        &["trim", "--pairs", "-q", "25", "-m", "50"],
        &["sample", "--pairs", "-p", "0.3"],
        &["sample", "--pairs", "-n", "100"],
        &["head", "--pairs", "-n", "20000"],
    ] {
        let one = ok(&[&["-j", "1"], args, &[p(&il)]].concat());
        let four = ok(&[&["-j", "4"], args, &[p(&il)]].concat());
        assert!(one == four, "{args:?}");
        assert!(
            !one.is_empty() && one.lines().count().is_multiple_of(8),
            "{args:?}"
        );
    }
}

#[test]
fn features_from_gff3() {
    let d = dir("gff");
    let genome = d.join("g.fa");
    // chr1: a CDS split by an intron; chr2: a minus-strand gene
    let fa = ">chr1 one\nCCATGAAAGTAAGTTT\nTAGTTTGGGTAACC\n>chr2\nTCAGCTCTTACGGCAT\n";
    fs::write(&genome, fa).unwrap();
    let ann = "##gff-version 3
chr1\tt\tgene\t1\t30\t.\t+\t.\tID=g1;Name=NAC1
chr1\tt\tmRNA\t1\t30\t.\t+\t.\tID=t1;Parent=g1
chr1\tt\texon\t1\t8\t.\t+\t.\tParent=t1
chr1\tt\texon\t20\t30\t.\t+\t.\tParent=t1
chr1\tt\tCDS\t3\t8\t.\t+\t0\tParent=t1
chr1\tt\tCDS\t20\t28\t.\t+\t0\tParent=t1
chr2\tt\tgene\t1\t16\t.\t-\t.\tID=g2
chr2\tt\tmRNA\t1\t16\t.\t-\t.\tID=t2;Parent=g2
chr2\tt\tCDS\t12\t16\t.\t-\t0\tParent=t2
chr2\tt\tCDS\t1\t4\t.\t-\t1\tParent=t2
chrX\tt\tCDS\t1\t3\t.\t+\t0\tID=lost
";
    let gff = d.join("a.gff3");
    fs::write(&gff, ann).unwrap();
    let (g, a) = (p(&genome), p(&gff));
    let (cds, err, success) = run(&["features", "-w", "0", "-G", g, a]);
    assert!(success, "{err}");
    assert_eq!(
        cds,
        ">t1 CDS chr1:3-28(+) gene=g1 name=NAC1\nATGAAATTTGGGTAA\n\
         >t2 CDS chr2:1-16(-) gene=g2\nATGCCCTGA\n"
    );
    assert!(
        err.contains("skipped 1 feature(s) on chrX: not in the genome"),
        "{err}"
    );
    let prot = ok(&["features", "-p", "-G", g, a]);
    assert!(
        prot.contains("NAC1\nMKFG\n") && prot.contains("g2\nMP\n"),
        "{prot}"
    );
    let tx = ok(&["features", "-t", "exon", "-w", "0", "-G", g, a]);
    assert!(
        tx.starts_with(">t1 mRNA chr1:1-30(+) gene=g1 name=NAC1 CDS=3-17\nCCATGAAATTTGGGTAACC\n"),
        "{tx}"
    );
    let gene = ok(&[
        "features", "-t", "gene", "-g", "nac1", "-w", "0", "-G", g, a,
    ]);
    assert_eq!(
        gene,
        ">g1 gene chr1:1-30(+)\nCCATGAAAGTAAGTTTTAGTTTGGGTAACC\n"
    );
    let list = ok(&["features", "-l", a]);
    assert!(
        list.contains("t1\tNAC1\tCDS\t3\t28\t+\t15\tchr1:join(3..8,20..28)\t\n"),
        "{list}"
    );
    assert!(
        list.contains("t2\tg2\tCDS\t1\t16\t-\t9\tchr2:complement(join(1..4,12..16))\t\n"),
        "{list}"
    );
    // the genome through its .fai, as BGZF with .gzi, or in a ##FASTA section
    ok(&["faidx", g]);
    assert_eq!(ok(&["features", "-w", "0", "-G", g, a]), cds);
    let bgz = d.join("g.fa.gz");
    ok(&["seq", "-o", p(&bgz), g]);
    ok(&["faidx", p(&bgz)]);
    assert_eq!(ok(&["features", "-w", "0", "-G", p(&bgz), a]), cds);
    let inline = d.join("b.gff3");
    fs::write(&inline, format!("{ann}##FASTA\n{fa}")).unwrap();
    assert_eq!(ok(&["features", "-w", "0", p(&inline)]), cds);
    // the library gives what the command writes
    for types in ["CDS", "exon", "gene", "all"] {
        let opts = mmft::features::Options {
            types: vec![types.into()],
            genome: Some(genome.clone()),
            ..Default::default()
        };
        let args = ["features", "-w", "0", "-t", types, "-G", g, a];
        assert_eq!(lib_fasta(a, &opts, false), ok(&args), "{types}");
    }
    let opts = mmft::features::Options::default();
    assert_eq!(lib_fasta(p(&inline), &opts, false), cds);
    let found = mmft::features::read(p(&inline), &opts).unwrap();
    assert_eq!(
        found.skipped[0].to_string(),
        "chrX: lost: not in the genome"
    );
    // no genome: a clear error
    let (_, err, success) = run(&["features", a]);
    assert!(!success && err.contains("-G"), "{err}");
    // GTF names transcripts by transcript_id
    let gtf = d.join("a.gtf");
    fs::write(
        &gtf,
        "chr1\tt\tCDS\t3\t8\t.\t+\t0\tgene_id \"g1\"; transcript_id \"t1\";\n\
         chr1\tt\tCDS\t20\t28\t.\t+\t0\tgene_id \"g1\"; transcript_id \"t1\";\n",
    )
    .unwrap();
    assert!(ok(&["features", "-w", "0", "-G", g, p(&gtf)]).ends_with("\nATGAAATTTGGGTAA\n"));
}

#[cfg(feature = "zstd")]
#[test]
fn zstd_input() {
    let (d, f) = fixture("zstd");
    let z = d.join("t.fa.zst");
    // two frames, as `cat a.zst b.zst` gives
    let mut data = zstd::stream::encode_all(&FA.as_bytes()[..40], 3).unwrap();
    data.extend(zstd::stream::encode_all(&FA.as_bytes()[40..], 19).unwrap());
    fs::write(&z, &data).unwrap();
    for cmd in [&["seq"][..], &["len"], &["stats"], &["grep", "-p", "s3"]] {
        let plain = ok(&[cmd, &[p(&f)]].concat());
        let zst = ok(&[cmd, &[p(&z)]].concat());
        assert_eq!(
            plain.replace(p(&f), "F"),
            zst.replace(p(&z), "F"),
            "{cmd:?}"
        );
    }
    let (out, _, success) = run_stdin(&["seq"], Some(&data));
    assert!(success);
    assert_eq!(out, ok(&["seq", p(&f)]));
    // can't be indexed
    let (_, err, success) = run(&["faidx", p(&z)]);
    assert!(!success && err.contains("zstd"), "{err}");
}

#[test]
fn plain_gzip_on_threads() {
    // big enough to be cut into chunks and decoded on several threads
    let d = dir("gzip");
    let mut s = 7u64;
    let mut fa = Vec::with_capacity(10_000_000);
    for i in 0..40 {
        fa.extend(format!(">r{i} desc\n").bytes());
        for _ in 0..4000 {
            for _ in 0..60 {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                fa.push(b"ACGT"[(s % 4) as usize]);
            }
            fa.push(b'\n');
        }
    }
    let f = d.join("r.fa");
    fs::write(&f, &fa).unwrap();
    let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(6));
    e.write_all(&fa).unwrap();
    let gz = e.finish().unwrap();
    assert!(gz.len() > 2_500_000);
    let z = d.join("r.fa.gz");
    fs::write(&z, &gz).unwrap();
    let plain = ok(&["seq", p(&f)]);
    let stats = ok(&["stats", p(&f)]).replace(p(&f), "F");
    for j in ["1", "4"] {
        assert!(ok(&["seq", "-j", j, p(&z)]) == plain, "-j {j}");
        assert_eq!(ok(&["stats", "-j", j, p(&z)]).replace(p(&z), "F"), stats);
    }
    // zero padding after the last member is fine, as for gzip
    let pad = d.join("pad.fa.gz");
    fs::write(&pad, [&gz[..], &[0u8; 1000]].concat()).unwrap();
    assert!(ok(&["seq", "-j", "4", p(&pad)]) == plain);
    // other bytes after it are ignored with a warning, as gzip does (a
    // list of file names appended to a cat of members, say), from a file
    // on any number of threads and from stdin
    let tail = [&gz[..], b"a.fa.gz\nb.fa.gz\n"].concat();
    let junk = d.join("junk.fa.gz");
    fs::write(&junk, &tail).unwrap();
    for j in ["1", "4"] {
        let (out, err, success) = run(&["seq", "-j", j, p(&junk)]);
        assert!(success && out == plain, "-j {j}");
        assert!(
            err.contains("ignored 16 bytes after the last gzip member"),
            "-j {j}: {err}"
        );
    }
    let (out, err, success) = run_stdin(&["seq"], Some(&tail));
    assert!(
        success && out == plain && err.contains("ignored 16 bytes"),
        "{err}"
    );
    // but something that starts like a member must be one; nor a wrong CRC
    let half = d.join("half.fa.gz");
    fs::write(&half, [&gz[..], &[0x1f, 0x8b, 0, 0]].concat()).unwrap();
    for j in ["1", "4"] {
        assert!(!run(&["seq", "-j", j, p(&half)]).2, "-j {j}");
    }
    assert!(!run_stdin(&["seq"], Some(&[&gz[..], &[0x1f, 0x8b, 0, 0]].concat())).2);
    let mut bad = gz.clone();
    let at = bad.len() - 8;
    bad[at] ^= 1;
    let crc = d.join("crc.fa.gz");
    fs::write(&crc, &bad).unwrap();
    for j in ["1", "4"] {
        let (_, err, success) = run(&["num", "-j", j, p(&crc)]);
        assert!(!success && err.contains("CRC"), "-j {j}: {err}");
    }
}

#[test]
fn spaces_in_sequence_lines_are_not_bases() {
    // spaces and tabs at the ends of lines (and CRLF): not bases, and the
    // .fai is samtools' (checked with samtools 1.20)
    let d = dir("spaces");
    let f = d.join("trailing.fa");
    fs::write(&f, ">a desc\nACGTAC \nGTACGT \nGG\n>b\nTTTT\t\r\nCC\n").unwrap();
    assert_eq!(ok(&["len", p(&f)]), "a\t14\nb\t6\n");
    assert_eq!(
        ok(&["seq", "-w", "0", p(&f)]),
        ">a desc\nACGTACGTACGTGG\n>b\nTTTTCC\n"
    );
    let want = ">a:5-9\nACGTA\n>b:3-6\nTTCC\n";
    assert_eq!(
        ok(&["extract", "--no-index", p(&f), "a:5-9", "b:3-6"]),
        want
    );
    ok(&["faidx", p(&f)]);
    let fai = fs::read_to_string(d.join("trailing.fa.fai")).unwrap();
    assert_eq!(fai, "a\t14\t8\t6\t8\nb\t6\t30\t4\t7\n");
    assert_eq!(ok(&["extract", p(&f), "a:5-9", "b:3-6"]), want);
    // inside lines: still not bases, but an index would point at the wrong
    // bytes, so faidx refuses (samtools doesn't) and extract reads the file
    let g = d.join("inside.fa");
    fs::write(&g, ">s\nAC GT\nAC GT\nA\n").unwrap();
    assert_eq!(ok(&["len", p(&g)]), "s\t9\n");
    let (_, err, success) = run(&["faidx", p(&g)]);
    assert!(!success && err.contains("spaces or tabs inside"), "{err}");
    assert_eq!(ok(&["extract", p(&g), "s:3-6"]), ">s:3-6\nGTAC\n");
    // a .fai made for such a file anyway (as samtools would) is refused
    // where it would give the wrong bases
    fs::write(d.join("inside.fa.fai"), "s\t9\t3\t4\t6\n").unwrap();
    let (_, err, success) = run(&["extract", p(&g), "s:1-4"]);
    assert!(!success && err.contains("don't match its .fai"), "{err}");
}

#[test]
fn bgzf_with_other_members_garbage_or_cuts() {
    // as tidk found: valid gzip that starts as BGZF, then a plain member
    let d = dir("bgzf-mixed");
    let a: String = (0..5000)
        .map(|i| format!(">a{i}\nACGTACGTAC\nGG\n"))
        .collect();
    let b = ">b x\nTTTT\n";
    let src = d.join("a.fa");
    fs::write(&src, &a).unwrap();
    let bg = d.join("a.fa.gz");
    ok(&["seq", "-o", p(&bg), p(&src)]);
    let z = fs::read(&bg).unwrap();
    let mixed = d.join("mixed.fa.gz");
    fs::write(&mixed, [&z[..], &flate_like_gzip(b.as_bytes())].concat()).unwrap();
    for j in ["1", "4"] {
        // no warnings (stderr has only warnings and errors with --quiet)
        let (out, err, success) = run(&["--quiet", "seq", "-j", j, p(&mixed)]);
        assert!(success && err.is_empty(), "-j {j}: {err}");
        assert_eq!(out, format!("{a}{b}"));
        assert_eq!(
            ok(&["len", "-j", j, p(&mixed)]).lines().last(),
            Some("b\t4")
        );
    }
    // it reads, but can't be indexed (a plain member has no blocks), so
    // faidx says so and extract reads it through
    let (_, err, success) = run(&["faidx", p(&mixed)]);
    assert!(!success && err.contains("isn't a BGZF block"), "{err}");
    assert!(!d.join("mixed.fa.gz.fai").exists());
    assert_eq!(ok(&["extract", p(&mixed), "b:2-3"]), ">b:2-3\nTT\n");
    // bytes after the end that aren't gzip: a warning, as gzip gives
    let junk = d.join("junk.fa.gz");
    fs::write(&junk, [&z[..], b"junk"].concat()).unwrap();
    let (out, err, success) = run(&["seq", p(&junk)]);
    assert!(
        success && out == a && err.contains("ignored 4 bytes"),
        "{err}"
    );
    // no end-of-file block: one warning, even where the file is read twice
    // (extract without an index builds one, then fetches)
    let noeof = d.join("noeof.fa.gz");
    fs::write(&noeof, &z[..z.len() - 28]).unwrap();
    let (out, err, success) = run(&["extract", p(&noeof), "a7:3-6"]);
    assert!(success && out == ">a7:3-6\nGTAC\n", "{err}");
    assert_eq!(err.matches("no end-of-file marker").count(), 1, "{err}");
    // cut inside a block: the same error at any thread count
    let cut = d.join("cut.fa.gz");
    fs::write(&cut, &z[..z.len() / 2]).unwrap();
    for j in ["1", "4"] {
        let (_, err, success) = run(&["stats", "-j", j, p(&cut)]);
        assert!(
            !success && err.contains("BGZF input is truncated: the block at byte 0"),
            "-j {j}: {err}"
        );
    }
}

/// `mmft ARGS` with no MM_* settings from the caller's environment, plus `env`.
fn run_env(args: &[&str], env: &[(&str, &str)]) -> (String, String, bool) {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmft"));
    c.args(args)
        .env_remove("MM_LOG")
        .env_remove("MM_NO_PROVENANCE")
        .env_remove("MM_PROGRESS");
    for (k, v) in env {
        c.env(k, v);
    }
    let o = c.stdin(Stdio::null()).output().unwrap();
    (
        String::from_utf8(o.stdout).unwrap(),
        String::from_utf8(o.stderr).unwrap(),
        o.status.success(),
    )
}

#[test]
fn run_log_on_stderr() {
    let (d, f) = fixture("runlog");
    let start = format!("mmft {} len · started ", env!("CARGO_PKG_VERSION"));
    // a start line naming the command, threads and input; the data on
    // stdout as ever; then the summary
    let (out, err, success) = run_env(&["-j", "3", "len", p(&f)], &[]);
    assert!(success);
    assert_eq!(out, "s1\t20\ns2\t16\ns3\t9\ns1dup\t20\n");
    let lines: Vec<&str> = err.lines().collect();
    assert_eq!(lines.len(), 2, "{err}");
    assert!(lines[0].starts_with(&start), "{err}");
    assert!(
        lines[0].contains(" · 3 threads · ")
            && lines[0].contains(&format!("t.fa ({} B)", FA.len())),
        "{err}"
    );
    assert!(lines[1].starts_with("mmft done in "), "{err}");
    // a report is a step
    let (_, err, _) = run_env(&["dedup", p(&f)], &[]);
    assert!(
        err.contains("\nmmft [0:00:00] dropped 1 duplicate record(s)\n"),
        "{err}"
    );
    // --quiet or MM_LOG=quiet: nothing for a run that succeeds; a flag wins
    // over MM_LOG
    for (args, env) in [
        (vec!["--quiet", "dedup"], vec![]),
        (vec!["dedup"], vec![("MM_LOG", "quiet")]),
    ] {
        let (_, err, success) = run_env(&[&args[..], &[p(&f)]].concat(), &env);
        assert!(success && err.is_empty(), "{args:?} {env:?}: {err}");
    }
    let (_, err, _) = run_env(&["--verbose", "len", p(&f)], &[("MM_LOG", "quiet")]);
    assert!(err.starts_with(&start), "{err}");
    // warnings and failures show at every level, with their texts
    let bed = d.join("x.bed");
    fs::write(&bed, "zz\t0\t5\n").unwrap();
    let (_, err, success) = run_env(&["--quiet", "mask", "-b", p(&bed), p(&f)], &[]);
    assert!(success);
    assert_eq!(
        err,
        "mmft: warning: 1 sequence(s) in the BED are not in the input\n"
    );
    let (_, err, success) = run_env(&["--quiet", "extract", p(&f), "nope"], &[]);
    assert!(!success);
    let lines: Vec<&str> = err.lines().collect();
    assert_eq!(lines.len(), 2, "{err}");
    assert!(lines[0].starts_with("mmft failed after "), "{err}");
    assert_eq!(
        lines[1],
        "mmft: error: 1 sequence name(s) not in the file: nope"
    );
    // --log FILE: the provenance record, then every line with clock times
    let log = d.join("run.log");
    let (_, err, success) = run_env(&["--quiet", "--log", p(&log), "dedup", p(&f)], &[]);
    assert!(success && err.is_empty(), "{err}");
    let text = fs::read_to_string(&log).unwrap();
    assert!(text.starts_with("#mm {\"tool\":\"mmft\""), "{text}");
    assert!(text.contains("] dropped 1 duplicate record(s)\n"), "{text}");
    assert!(text.contains("] mmft done in "), "{text}");
    // the logging flags are long only: -v is still grep's invert and -q
    // trim's quality cut
    assert_eq!(
        ok(&["grep", "-v", "-p", "s1,s2,s3", p(&f)]),
        ">s1dup dup of s1\nACGTACGTNNNNacgtacGG\n"
    );
    let (_, err, _) = run_env(&["--quiet", "--verbose", "len", p(&f)], &[]);
    assert!(err.contains("cannot be used with"), "{err}");
}

/// mm-io 0.2.0 opened the --log file before reading, so `--log x.fa ...
/// x.fa` replaced the input with the log; 0.2.1 refuses it.
#[test]
fn log_file_never_overwrites_an_input() {
    let (d, f) = fixture("loginput");
    let mut targets = vec![f.clone()];
    #[cfg(unix)]
    {
        let link = d.join("link.fa");
        std::os::unix::fs::symlink(&f, &link).unwrap();
        targets.push(link);
    }
    for log in targets {
        let (out, err, success) = run_env(&["--log", p(&log), "len", p(&f)], &[]);
        assert!(!success && out.is_empty(), "{}: {err}", log.display());
        assert!(err.contains("mmft: error: --log:"), "{err}");
        assert_eq!(fs::read_to_string(&f).unwrap(), FA, "{}", log.display());
    }
}

/// Every command that reads its input files through counts each file's
/// bytes once (compressed bytes for gzip and BGZF), on one thread or
/// several: `--verbose` shows the progress line's last report.
#[test]
fn progress_counts_whole_inputs() {
    let (d, f) = fixture("progress");
    let gz = d.join("t.fa.gz");
    fs::write(&gz, flate_like_gzip(FA.as_bytes())).unwrap();
    let bg = d.join("t.bgz");
    ok(&["seq", "-o", p(&bg), p(&f)]);
    let bed = d.join("r.bed");
    fs::write(&bed, "s1\t0\t5\n").unwrap();
    let cmds: &[&[&str]] = &[
        &["stats"],
        &["gc"],
        &["comp"],
        &["gaps"],
        &["locate", "-p", "ACG"],
        &["windows", "-W", "5"],
        &["contigs"],
        &["dust"],
        &["mask", "-b", p(&bed)],
        &["extract", "-r", "1-5"],
        &["grep", "-v", "-p", "s3"],
        &["seq", "-m", "1"],
        &["wrap"],
        &["translate"],
        &["sample", "-p", "1"],
        &["sort"],
        &["dedup"],
        &["rename", "-p", "x"],
        &["merge"],
        &["rotate", "-p", "1"],
        &["telomere"],
        &["skew"],
    ];
    for file in [&f, &gz, &bg] {
        let size = fs::metadata(file).unwrap().len();
        for threads in ["1", "4"] {
            for c in cmds {
                let mut args = vec!["--verbose", "-j", threads];
                args.extend_from_slice(c);
                args.push(p(file));
                let (_, err, success) = run_env(&args, &[]);
                assert!(success, "{args:?}: {err}");
                let want = format!("reading done: {size} B in ");
                assert!(err.contains(&want), "{args:?}: no '{want}' in\n{err}");
            }
        }
    }
    // stdin: counted too; an index alone (len with a .fai): no progress line
    let (_, err, _) = run_stdin(&["--verbose", "stats"], Some(FA.as_bytes()));
    assert!(
        err.contains(&format!("reading done: {} B in ", FA.len())),
        "{err}"
    );
    ok(&["faidx", p(&f)]);
    let (_, err, _) = run_env(&["--verbose", "len", p(&f)], &[]);
    assert!(!err.contains("reading"), "{err}");
}

/// `orfs` writes what EMBOSS getorf 6.6.0 writes (less the trailing space
/// getorf leaves on a header without a description): the expected outputs
/// are getorf's, run with `-minsize 6` and `-minsize 6 -find 3`.
#[test]
fn orfs_as_getorf() {
    let d = dir("orfs");
    let f = d.join("o.fa");
    let fa = ">a\nATGAAATAGCCCATGTTTGGGTAACCCATGCATGCAAATGA\n>b some gene\nCCCTTACATCATTGA\n";
    fs::write(&f, fa).unwrap();
    let f = f.to_str().unwrap();
    let getorf = ">a_1 [1 - 6]\nMK\n>a_2 [10 - 21]\nPMFG\n>a_3 [25 - 39]\nPMHAN\n>a_4 [5 - 40]\nNSPCLGNPCMQM\n\
                  >a_5 [3 - 38]\nEIAHVWVTHACK\n>a_6 [41 - 3] (REVERSE SENSE)\nSFACMGYPNMGYF\n\
                  >a_7 [40 - 2] (REVERSE SENSE)\nHLHAWVTQTWAIS\n>a_8 [39 - 1] (REVERSE SENSE)\nICMHGLPKHGLFH\n\
                  >b_1 [2 - 13] some gene\nPYII\n>b_2 [3 - 14] some gene\nLTSL\n>b_3 [1 - 12] some gene\nPLHH\n\
                  >b_4 [15 - 7] (REVERSE SENSE) some gene\nSMM\n>b_5 [8 - 3] (REVERSE SENSE) some gene\nCK\n\
                  >b_6 [13 - 2] (REVERSE SENSE) some gene\nNDVR\n";
    let (out, err, ok) = run(&["--quiet", "orfs", "-m", "6", f]);
    assert!(ok, "{err}");
    assert_eq!(out, getorf);
    let (out, _, _) = run_stdin(&["--quiet", "orfs", "-m", "6"], Some(fa.as_bytes()));
    assert_eq!(out, getorf, "stdin");
    let getorf_find3 = ">a_1 [1 - 6]\nATGAAA\n>a_2 [13 - 21]\nATGTTTGGG\n>a_3 [28 - 39]\nATGCATGCAAAT\n\
                        >a_4 [32 - 40]\nATGCAAATG\n>a_5 [29 - 3] (REVERSE SENSE)\nATGGGTTACCCAAACATGGGCTATTTC\n\
                        >a_6 [33 - 1] (REVERSE SENSE)\nATGCATGGGTTACCCAAACATGGGCTATTTCAT\n\
                        >b_1 [12 - 7] (REVERSE SENSE) some gene\nATGATG\n";
    let (out, _, _) = run(&["--quiet", "orfs", "-s", "-n", "-m", "6", f]);
    assert_eq!(out, getorf_find3);
    // BED: 0-based, reverse-strand rows from END to START
    let (out, _, _) = run(&["--quiet", "orfs", "-b", "-m", "6", "-F", f]);
    assert_eq!(out.lines().next(), Some("a\t0\t6\ta_1\t0\t+"));
    assert_eq!(out.lines().count(), 8);
    let (out, _, _) = run(&["--quiet", "orfs", "-b", "-m", "6", f]);
    assert!(out.contains("a\t2\t41\ta_6\t0\t-\n"), "{out}");
    // circular: getorf's header gives END 0 for this reverse-strand ORF
    // (base 12, then 1-8); in BED it crosses the origin (0.10.0 wrote -1 8)
    let c = d.join("c.fa");
    fs::write(&c, ">s27\nCCGGGTCGTTAC\n").unwrap();
    let c = c.to_str().unwrap();
    let (out, _, _) = run(&["--quiet", "orfs", "-c", "-m", "0", c]);
    assert!(
        out.contains(">s27_4 [8 - 0] (REVERSE SENSE)\nRPG\n"),
        "{out}"
    );
    let (out, _, _) = run(&["--quiet", "orfs", "-c", "-b", "-m", "0", c]);
    assert!(out.contains("s27\t11\t20\ts27_4\t0\t-\n"), "{out}");
    // errors
    for (args, msg) in [
        (&["orfs", "-T", "7", f][..], "unknown genetic code 7"),
        (
            &["orfs", "-m", "90", "-M", "30", f][..],
            "is more than --max-len",
        ),
        (&["orfs", "-b", "-n", f][..], "cannot be used with"),
    ] {
        let (_, err, ok) = run(args);
        assert!(!ok && err.contains(msg), "{args:?}: {err}");
    }
}

/// Records are handed to the threads in batches; the output is the same,
/// in the same order, whatever the thread count.
#[test]
fn orfs_same_on_any_thread_count() {
    let d = dir("orfs-threads");
    let f = d.join("big.fa");
    let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
    let mut fa = String::new();
    for i in 0..1500 {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        let n = 200 + (x % 3800) as usize;
        fa.push_str(&format!(">r{i}\n"));
        for _ in 0..n {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            fa.push(b"ACGTacgtN"[(x % 9) as usize] as char);
        }
        fa.push('\n');
    }
    fs::write(&f, &fa).unwrap();
    let f = f.to_str().unwrap();
    for extra in [&[][..], &["-s", "-n"][..], &["-c", "-b"][..]] {
        let mut outs = Vec::new();
        for j in ["1", "4"] {
            let mut args = vec!["--quiet", "-j", j, "orfs", "-m", "150"];
            args.extend_from_slice(extra);
            args.push(f);
            let (out, err, ok) = run(&args);
            assert!(ok, "{err}");
            outs.push(out);
        }
        assert!(outs[0].len() > 10_000, "{extra:?}: too few ORFs to test");
        assert!(outs[0] == outs[1], "{extra:?}: -j 1 and -j 4 differ");
    }
}
