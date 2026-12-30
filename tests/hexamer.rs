//! `mmft hextable` and `mmft hexamer` against golden files in
//! tests/data/hexamer: the table and `--classic` outputs are those of Durbin's
//! hextable and hexamer (hexamer with its middle-base fix); the default
//! outputs are those of the exact reference in bench/hexamer/vs_hexamer.py
//! (`--emit`). AH6.dna and train.fa (200 of worm.coding's sequences) are
//! hexamer's example data.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

fn data(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/hexamer")
        .join(name)
        .to_string_lossy()
        .into_owned()
}

fn golden(name: &str) -> String {
    std::fs::read_to_string(data(name)).unwrap()
}

/// Runs mmft (quietly) with `args`, feeding `input` on stdin: (stdout,
/// stderr, success).
fn mmft(args: &[&str], input: Option<&[u8]>) -> (String, String, bool) {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmft"));
    c.arg("--quiet")
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    let mut child = c.spawn().unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let input = input.map(|i| i.to_vec());
    let feed = std::thread::spawn(move || {
        if let Some(i) = input {
            let _ = stdin.write_all(&i);
        }
    });
    let out = child.wait_with_output().unwrap();
    feed.join().unwrap();
    (
        String::from_utf8(out.stdout).unwrap(),
        String::from_utf8(out.stderr).unwrap(),
        out.status.success(),
    )
}

/// A file of its own under cargo's target dir, removed when dropped.
struct Temp(PathBuf);

impl Temp {
    fn new(name: &str, content: &[u8]) -> Temp {
        let p = Path::new(env!("CARGO_TARGET_TMPDIR"))
            .join(format!("mmft-hexamer-{}-{name}", std::process::id()));
        std::fs::write(&p, content).unwrap();
        Temp(p)
    }

    fn path(&self) -> &str {
        self.0.to_str().unwrap()
    }
}

impl Drop for Temp {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

#[test]
fn table_is_hextables() {
    let (out, err, ok) = mmft(&["hextable", &data("train.fa")], None);
    assert!(ok, "{err}");
    assert_eq!(out, golden("train.hex"));
}

#[test]
fn classic_is_hexamers() {
    let (t, ah6) = (data("train.hex"), data("AH6.dna"));
    for (opts, want) in [
        (&["-T", "10"][..], "classic.T10.gff"),
        (&["-n", "-T", "10"][..], "classic.n.T10.gff"),
        (&["-S", "-T", "5"][..], "classic.S.T5.tsv"),
    ] {
        for j in ["1", "3"] {
            let mut args = vec!["hexamer", "--classic", "-j", j, "-F", "worm"];
            args.extend_from_slice(opts);
            args.extend_from_slice(&[&t, &ah6]);
            let (out, err, ok) = mmft(&args, None);
            assert!(ok, "{err}");
            assert_eq!(out, golden(want), "{opts:?}");
        }
    }
}

#[test]
fn default_is_the_exact_reference() {
    let (t, ah6) = (data("train.hex"), data("AH6.dna"));
    for (opts, want) in [
        (&["-T", "10"][..], "default.T10.gff3"),
        (&["-n", "-T", "10"][..], "default.n.T10.gff3"),
        (&["-S", "-T", "5"][..], "default.S.T5.tsv"),
    ] {
        let mut args = vec!["hexamer", "-F", "worm"];
        args.extend_from_slice(opts);
        args.extend_from_slice(&[&t, &ah6]);
        let (out, err, ok) = mmft(&args, None);
        assert!(ok, "{err}");
        assert_eq!(out, golden(want), "{opts:?}");
    }
}

/// A sequence over 1 Mb is scanned a frame per thread; the output is the
/// same as with one thread, and its segments are AH6's where it is AH6.
#[test]
fn long_sequences_split_by_frame() {
    let ah6: String = golden("AH6.dna").lines().skip(1).collect();
    let copies = 1_100_000 / ah6.len() + 1;
    let mut fa = b">long\n".to_vec();
    for _ in 0..copies {
        fa.extend_from_slice(ah6.as_bytes());
    }
    fa.push(b'\n');
    let f = Temp::new("long.fa", &fa);
    let t = data("train.hex");
    for mode in [None, Some("--classic"), Some("--best")] {
        let mut outs = Vec::new();
        for j in ["1", "4"] {
            let mut args = vec!["hexamer", "-j", j, "-T", "30"];
            args.extend(mode);
            args.extend_from_slice(&[&t, f.path()]);
            let (out, err, ok) = mmft(&args, None);
            assert!(ok, "{err}");
            outs.push(out);
        }
        assert_eq!(outs[0], outs[1], "{mode:?}");
        assert!(outs[0].lines().count() > copies * 5, "{mode:?}");
    }
}

/// --best keeps some of the default lines, in order; no two kept segments
/// share half of the shorter, and each dropped one shares half with a kept
/// one that scores at least as much.
#[test]
fn best_keeps_the_best_of_overlapping() {
    let (t, ah6) = (data("train.hex"), data("AH6.dna"));
    let run = |extra: &[&str]| {
        let mut args = vec!["hexamer", "-T", "5"];
        args.extend_from_slice(extra);
        args.extend_from_slice(&[&t, &ah6]);
        let (out, err, ok) = mmft(&args, None);
        assert!(ok, "{err}");
        out
    };
    let (all, best) = (run(&[]), run(&["--best"]));
    let segs = |out: &str| -> Vec<(String, usize, usize, f64)> {
        out.lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (
                    l.to_string(),
                    f[3].parse().unwrap(),
                    f[4].parse().unwrap(),
                    f[5].parse().unwrap(),
                )
            })
            .collect()
    };
    let (all, best) = (segs(&all), segs(&best));
    assert!(
        best.len() * 2 < all.len() && !best.is_empty(),
        "{} of {}",
        best.len(),
        all.len()
    );
    let mut it = all.iter();
    assert!(best.iter().all(|b| it.any(|a| a.0 == b.0)), "not in order");
    let half = |a: &(String, usize, usize, f64), b: &(String, usize, usize, f64)| {
        let shared = (a.2.min(b.2) + 1).saturating_sub(a.1.max(b.1));
        shared > 0 && 2 * shared > (a.2 - a.1).min(b.2 - b.1)
    };
    for (i, a) in best.iter().enumerate() {
        assert!(
            !best[i + 1..].iter().any(|b| half(a, b)),
            "{} overlaps",
            a.0
        );
    }
    for a in all.iter().filter(|a| !best.contains(a)) {
        assert!(
            best.iter().any(|b| half(a, b) && b.3 >= a.3),
            "{} dropped",
            a.0
        );
    }
}

#[test]
fn reading_goes_on_past_codes_hexamer_stopped_at() {
    // hexamer stopped reading at the R, the empty record and the CRLF ends,
    // dropping the rest without a word
    let t = data("train.hex");
    let fa = b">a\nACGTRACGTACGTAAA\n>empty\n>b\r\nATGGCCAAATTTGGG\r\n>c\nATGNNNGCC\n";
    let (out, err, ok) = mmft(&["hexamer", "-S", "-T", "-1000", &t, "-"], Some(fa));
    assert!(ok, "{err}");
    let ids: Vec<&str> = out
        .lines()
        .skip(1)
        .map(|l| l.split('\t').next().unwrap())
        .collect();
    assert_eq!(ids, ["a", "empty", "b", "c"]);
    // CRLF reads as LF
    let lf = b">b\nATGGCCAAATTTGGG\n";
    let b_at = fa.windows(3).position(|w| w == b">b\r").unwrap();
    let (a, _, _) = mmft(&["hexamer", "-T", "-1000", &t, "-"], Some(&fa[b_at..]));
    let (b, _, _) = mmft(&["hexamer", "-T", "-1000", &t, "-"], Some(lf));
    assert_eq!(
        a.lines().take(4).collect::<Vec<_>>(),
        b.lines().take(4).collect::<Vec<_>>()
    );
}

#[test]
fn segments_stop_at_n() {
    // a coding stretch broken by an N: no segment spans it
    let ah6: String = golden("AH6.dna").lines().skip(1).collect();
    let mut s = ah6[..12_000].to_string();
    s.replace_range(6000..6001, "N");
    let fa = format!(">x\n{s}\n");
    let (out, err, ok) = mmft(
        &["hexamer", "-T", "0", &data("train.hex"), "-"],
        Some(fa.as_bytes()),
    );
    assert!(ok, "{err}");
    for l in out.lines().skip(1) {
        let f: Vec<usize> = l
            .split('\t')
            .skip(3)
            .take(2)
            .map(|x| x.parse().unwrap())
            .collect();
        assert!(f[1] < 6001 || f[0] > 6001, "{l}");
        // whole codons
        assert_eq!((f[1] - f[0] + 1) % 3, 0, "{l}");
    }
}

#[test]
fn errors_say_what_is_wrong() {
    let bad = Temp::new("bad.hex", b"1 2 3\n");
    let (_, err, ok) = mmft(&["hexamer", bad.path(), &data("AH6.dna")], None);
    assert!(!ok && err.contains("has 3 numbers"), "{err}");
    let (_, err, ok) = mmft(&["hextable", "--code", "7", &data("train.fa")], None);
    assert!(!ok && err.contains("unknown genetic code 7"), "{err}");
    let (_, err, ok) = mmft(&["hextable", "-"], Some(b">a\nATGAA\n"));
    assert!(!ok && err.contains("no hexamers"), "{err}");
    let (_, err, ok) = mmft(
        &[
            "hexamer",
            "--best",
            "--classic",
            &data("train.hex"),
            &data("AH6.dna"),
        ],
        None,
    );
    assert!(!ok && err.contains("cannot be used with"), "{err}");
}

#[test]
fn background_table_works() {
    // hextable -2 crashed (double free); mmft writes the log-likelihood table
    let (out, err, ok) = mmft(
        &["hextable", "-2", &data("AH6.dna"), &data("train.fa")],
        None,
    );
    assert!(ok, "{err}");
    assert_eq!(out.split_ascii_whitespace().count(), 4096);
    assert_ne!(out, golden("train.hex"));
}
