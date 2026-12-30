#!/usr/bin/env python3
"""Seeded differential test of `mmft hextable` and `mmft hexamer` (see README.md).

Each case draws a random FASTA (records of 0 to 20,000 bases with pieces of real
coding sequence from worm.coding spliced in on either strand, N runs, lowercase,
several line widths) and random settings (-T, -n, -S, -j), then checks:

  classic   mmft hexamer --classic against Durbin's hexamer (with the middle-base
            fix, hexamer_b2), byte for byte, on input it reads: ACGTN only, no
            empty records, no CRLF
  default   mmft hexamer against this script's own exact implementation: maximal
            segments by Ruzzo and Tompa in integer millionths of a bit, N and
            other codes as breaks, every base of a segment's hexamers, GFF3 sorted
            by position. These inputs may also carry IUPAC codes, U, CRLF line
            ends and empty records.
  hextable  mmft hextable against hextable (with the -2 fix, hextable_b1), on
            random training sets (and backgrounds) of ACGT sequences

usage: vs_hexamer.py --ref DIR [--seed N] [--iters N] [--big]
       vs_hexamer.py --emit TABLE FASTA T [-n] [-S] [-F NAME]   (the reference's output)
  DIR from build_ref.sh; MMFT=path/to/mmft to test a given build
"""
import argparse
import os
import random
import subprocess
import sys
import tempfile
from decimal import Decimal, ROUND_HALF_EVEN

MMFT = os.environ.get("MMFT", "mmft")
CODE = {}
for i, c in enumerate("ACGT"):
    CODE[ord(c)] = CODE[ord(c.lower())] = i
CODE[ord("U")] = CODE[ord("u")] = 3
ALLOWED = set(b"abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789.:^*$@!+_?|-")


def read_table_micro(path):
    toks = open(path).read().split()
    assert len(toks) == 4096
    return [int((Decimal(t) * 1000000).to_integral_value(ROUND_HALF_EVEN)) for t in toks]


def read_fasta(path):
    recs, name, seq = [], None, bytearray()
    for line in open(path, "rb"):
        if line.startswith(b">"):
            if name is not None:
                recs.append((name, bytes(seq)))
            name, seq = line[1:].split()[0] if line[1:].split() else b"", bytearray()
        else:
            seq.extend(b for b in line if 33 <= b <= 126)
    if name is not None:
        recs.append((name, bytes(seq)))
    return recs


def ruzzo_tompa(xs):
    """All maximal scoring segments of integer scores, (a, b, score)."""
    segs, done = [], []  # [a, b, L, R]
    cum = 0
    for i, v in enumerate(xs):
        prev = cum
        cum += v
        if v <= 0:
            continue
        seg = [i, i, prev, cum]
        while True:
            j = len(segs) - 1
            while j >= 0 and segs[j][2] >= seg[2]:
                j -= 1
            if j < 0:
                # below every candidate's start: none of them can grow again
                done.extend(segs)
                segs = [seg]
                break
            if segs[j][3] >= seg[3]:
                segs.append(seg)
                break
            seg = [segs[j][0], seg[1], segs[j][2], seg[3]]
            del segs[j:]
    return [(a, b, r - l) for a, b, l, r in done + segs]


def frames(codes, step):
    n = len(codes)
    for rev in (False, True):
        s = codes if not rev else [3 - c if c < 4 else 4 for c in reversed(codes)]
        for off in range(step):
            hexes, p = [], off
            while p + 6 <= n:
                w = s[p:p + 6]
                if max(w) > 3:
                    hexes.append(None)
                else:
                    i = 0
                    for c in w:
                        i = (i << 2) | c
                    hexes.append(i)
                p += step
            yield rev, off, hexes


def fmt_score(micro):
    d = (Decimal(micro) / Decimal(1000000)).quantize(Decimal("0.0001"), ROUND_HALF_EVEN)
    return str(d)


def seqid(name):
    return "".join(chr(b) if b in ALLOWED else "%%%02X" % b for b in name)


def default_ref(tab, recs, thresh_micro, step, summary, feature):
    out = ["id\tlength\tsegments\tcovered\tcovered_pct\n" if summary else "##gff-version 3\n"]
    for name, seq in recs:
        codes = [CODE.get(b, 4) for b in seq]
        n = len(codes)
        segs = []
        for rev, off, hexes in frames(codes, step):
            run, start = [], 0
            for m in range(len(hexes) + 1):
                if m == len(hexes) or hexes[m] is None:
                    for a, b, s in ruzzo_tompa(run):
                        if s > thresh_micro:
                            a, b = a + start, b + start
                            first, last = off + a * step, off + b * step + 5
                            se = (n - last, n - first) if rev else (first + 1, last + 1)
                            segs.append((se[0], se[1], rev, s))
                    run, start = [], m + 1
                else:
                    run.append(tab[hexes[m]])
        segs.sort()
        if summary:
            cov, reach = 0, 0
            for s, e, _, _ in segs:
                if e > reach:
                    cov += e - max(s, reach + 1) + 1
                    reach = e
            pct = 100.0 * cov / n if n else 0.0
            out.append("%s\t%d\t%d\t%d\t%.2f\n" % (name.decode(), n, len(segs), cov, pct))
        else:
            ph = "0" if step == 3 else "."
            sid = seqid(name)
            for s, e, rev, sc in segs:
                out.append("%s\thexamer\t%s\t%d\t%d\t%s\t%s\t%s\t.\n"
                           % (sid, feature, s, e, fmt_score(sc), "-" if rev else "+", ph))
    return "".join(out)


def revcomp(s):
    return s[::-1].translate(bytes.maketrans(b"ACGTacgt", b"TGCAtgca"))


def random_fasta(rng, coding, classic, big=False):
    recs = []
    for k in range(1 if big else rng.randint(1, 5)):
        if big:
            n = 3_000_000
        else:
            n = rng.choice([0, rng.randint(1, 10), rng.randint(10, 500), rng.randint(500, 20000)])
        if classic and n == 0:
            n = rng.randint(1, 50)  # hexamer stops reading at an empty record
        w = [rng.random() for _ in range(4)]
        seq = bytearray(rng.choices(b"ACGT", weights=w, k=n))
        # pieces of real coding sequence, either strand
        for _ in range(rng.randint(0, 4 + n // 3000)):
            if n < 100:
                break
            c = rng.choice(coding)
            if rng.random() < 0.5:
                c = revcomp(c)
            at = rng.randrange(0, max(1, n - len(c)))
            seq[at:at + len(c)] = c[: n - at]
        for _ in range(rng.randint(0, 3)):
            if n == 0:
                break
            at = rng.randrange(n)
            seq[at:at + rng.randint(1, 60)] = b"N" * min(60, n - at)
            del seq[n:]
        if not classic:
            for _ in range(rng.randint(0, 3)):
                if n:
                    seq[rng.randrange(n)] = rng.choice(b"RYKMSWBDHVnU")
        if n and rng.random() < 0.3:
            a = rng.randrange(n)
            b = min(n, a + rng.randint(1, 3000))
            seq[a:b] = bytes(seq[a:b]).lower()
        name = "r%d" % k
        if not classic and rng.random() < 0.2:
            name += rng.choice(["|x", ";y=1", "%z", "#w"])
        desc = rng.choice(["", " some description"])
        recs.append((name + desc, bytes(seq)))
    width = rng.choice([0, 60, 80])
    eol = b"\r\n" if (not classic and rng.random() < 0.15) else b"\n"
    out = bytearray()
    for name, seq in recs:
        out += b">" + name.encode() + eol
        if width == 0 or not seq:
            out += seq + eol
        else:
            for i in range(0, len(seq), width):
                out += seq[i:i + width] + eol
    return bytes(out)


def run(cmd):
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    return p.returncode, p.stdout.decode(errors="replace"), p.stderr.decode(errors="replace")


def first_diff(a, b):
    la, lb = a.splitlines(), b.splitlines()
    for i, (x, y) in enumerate(zip(la, lb)):
        if x != y:
            return "line %d:\n  want %s\n  got  %s" % (i + 1, x, y)
    return "line %d: lengths differ (%d vs %d lines)" % (min(len(la), len(lb)) + 1, len(la), len(lb))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", help="the C build (build_ref.sh)")
    ap.add_argument("--emit", nargs=3, metavar=("TABLE", "FASTA", "T"),
                    help="print this script's default-mode output and stop (-n, -S below)")
    ap.add_argument("-n", action="store_true")
    ap.add_argument("-S", action="store_true")
    ap.add_argument("-F", default="worm")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--iters", type=int, default=200)
    ap.add_argument("--big", action="store_true", help="also a 3 Mb record (split by frame)")
    ap.add_argument("--keep", help="save failing inputs here")
    a = ap.parse_args()
    if a.emit:
        tab, fa, t = a.emit
        sys.stdout.write(default_ref(read_table_micro(tab), read_fasta(fa), int(Decimal(t) * 1000000),
                                     1 if a.n else 3, a.S, a.F))
        return
    if not a.ref:
        ap.error("--ref is needed")
    rng = random.Random(a.seed)
    ref = os.path.abspath(a.ref)
    coding = [s for _, s in read_fasta(os.path.join(ref, "worm.coding"))]
    tabs = {3: os.path.join(ref, "worm.hex"), 1: os.path.join(ref, "worm_n.hex")}
    micro = {k: read_table_micro(v) for k, v in tabs.items()}
    counts = {"classic": [0, 0], "default": [0, 0], "hextable": [0, 0], "lines": 0}
    tmp = tempfile.mkdtemp(prefix="vs_hexamer.", dir=os.environ.get("TMPDIR"))
    fa = os.path.join(tmp, "t.fa")

    def fail(kind, why, extra=""):
        counts[kind][1] += 1
        print("FAIL %s: %s %s" % (kind, why, extra), flush=True)
        if a.keep:
            os.makedirs(a.keep, exist_ok=True)
            dst = os.path.join(a.keep, "fail%d.fa" % sum(c[1] for k, c in counts.items() if k != "lines"))
            os.replace(fa, dst)
            print("  input kept as", dst)

    cases = [False] * a.iters + ([True] if a.big else [])
    for i, big in enumerate(cases):
        classic = big or rng.random() < 0.5
        open(fa, "wb").write(random_fasta(rng, coding, classic, big))
        step = 1 if rng.random() < 0.25 else 3
        t = rng.choice(["-2", "0", "3", "10", "20", "40"])
        summary = rng.random() < 0.2
        jobs = str(rng.choice([1, 3, 8]))
        opts = ["-T", t] + (["-n"] if step == 1 else []) + (["-S"] if summary else [])
        mm = [MMFT, "hexamer", "--quiet", "-j", jobs, "-F", "worm"] + opts + [tabs[step], fa]
        kinds = ["classic", "default"] if big else ["classic" if classic else "default"]
        for kind in kinds:
            if kind == "classic":
                rc, want, err = run([os.path.join(ref, "hexamer_b2")] + opts + ["-F", "worm", tabs[step], fa])
                rc2, got, err2 = run(mm[:2] + ["--classic"] + mm[2:])
            else:
                want = default_ref(micro[step], read_fasta(fa), int(Decimal(t) * 1000000), step, summary, "worm")
                rc2, got, err2 = run(mm)
            counts[kind][0] += 1
            counts["lines"] += got.count("\n")
            if rc2 != 0:
                fail(kind, "mmft failed: " + err2.strip(), " ".join(mm))
            elif got != want:
                fail(kind, " ".join(mm), first_diff(want, got))
        if big:
            # one thread and several give the same
            for extra in ([], ["--classic"]):
                outs = [run(mm[:2] + extra + ["-j", j] + mm[4:])[1] for j in ("1", "8")]
                counts["default"][0] += 1
                if outs[0] != outs[1]:
                    fail("default", "-j 1 and -j 8 differ " + " ".join(extra))

    # hextable: random training sets of ACGT sequences of whole codons
    tr, bg = os.path.join(tmp, "train.fa"), os.path.join(tmp, "bg.fa")
    for i in range(max(1, a.iters // 10)):
        seqs = rng.sample(coding, rng.randint(1, 300))
        open(tr, "wb").write(b"".join(b">t%d\n%s\n" % (k, s) for k, s in enumerate(seqs)))
        args = []
        if rng.random() < 0.4:
            bseq = [bytes(rng.choices(b"ACGT", k=rng.randint(10, 3000))) for _ in range(rng.randint(1, 50))]
            open(bg, "wb").write(b"".join(b">b%d\n%s\n" % (k, s) for k, s in enumerate(bseq)))
            args = ["-2", bg]
        out = os.path.join(tmp, "c.hex")
        run([os.path.join(ref, "hextable_b1"), "-o", out] + args + [tr])
        rc, got, err = run([MMFT, "hextable", "--quiet"] + args + [tr])
        counts["hextable"][0] += 1
        if rc != 0 or got != open(out).read():
            fail("hextable", " ".join(args), err.strip())

    for f in os.listdir(tmp):
        os.remove(os.path.join(tmp, f))
    os.rmdir(tmp)
    print("cases: classic %d (%d failed), default %d (%d failed), hextable %d (%d failed); %d lines compared"
          % (counts["classic"][0], counts["classic"][1], counts["default"][0], counts["default"][1],
             counts["hextable"][0], counts["hextable"][1], counts["lines"]))
    sys.exit(1 if any(c[1] for k, c in counts.items() if k != "lines") else 0)


main()
