#!/usr/bin/env python3
"""Differential test of `mmft orfs` against EMBOSS getorf 6.6.0, on random
FASTA and random settings (seeded, so a failure reproduces exactly).

    vs_getorf.py --seed 1 --iters 500 [--iupac] [--keep DIR]
    MMFT=bin/mmft_frozen vs_getorf.py ...      (GETORF= likewise)

Both outputs are compared byte for byte, after the one deliberate change:
getorf ends a header with a space when the record has no description;
mmft doesn't. What is left out on purpose (documented differences):
- gaps ('-', '.'): getorf deletes them, so its positions skip them; mmft
  counts them as positions, as `mmft extract` does;
- U in nucleotide output: getorf writes T;
- IUPAC codons: mmft gives an amino acid (or a stop) only when every reading
  of the codon agrees, else X. EMBOSS resolves ambiguity in the third base,
  plus one codon per amino acid, the union of its codons, which is sometimes
  wrong. In the standard code EMBOSS has ATS=I, TRR=stop, YTN=L, WSN=S,
  MGN=R (each also reads as another amino acid) and X for ATW (I), TRA
  (stop), YTA/YTG/YTR (L), MGA/MGG/MGR (R). With --iupac the harness takes
  both tools' translation of all 3,375 IUPAC codons (transeq, mmft
  translate) and counts a difference as explained only if every differing
  residue is on a codon the two translate differently, and every ORF that
  only one tool reports has, in its frame between the last stop both see
  and its end, a codon that only one of them calls a stop;
- start codons of tables 3 and 13, where EMBOSS's tables predate NCBI's
  (so start-to-stop runs use other tables);
- a circular sequence's frame with no stop codon (getorf reports it as the
  frame three times round): getorf drops frame 3 unless it is at least -M
  long (">=" for "<="), and writes protein even with -find 2. So these
  reports are left out of both outputs before comparing when they are frame
  3 or nucleotides, and the ORFs renumbered; frames 1 and 2 as proteins are
  compared.
Settings with -m above -M are not drawn: getorf reports nothing, mmft stops
with an error.
"""

import argparse
import itertools
import json
import os
import re
import random
import shutil
import subprocess
import sys
import tempfile

GETORF = os.environ.get("GETORF", "/software/team301/EMBOSS-6.6.0/emboss/getorf")
MMFT = os.environ.get("MMFT", "/software/team301/mmft/target/release/mmft")
# tables whose start codons EMBOSS and NCBI agree on (0 = ATG only)
SAME_STARTS = [0, 1, 2, 4, 5, 6, 9, 10, 11, 12, 14, 15, 16, 21, 22, 23]
ALL_TABLES = SAME_STARTS + [3, 13]


def random_fasta(rng, iupac):
    """FASTA text and each record's (name, length)."""
    recs = []
    lens = []
    for i in range(rng.randint(1, 5)):
        n = rng.choice([rng.randint(1, 12), rng.randint(13, 300), rng.randint(300, 5000)])
        # stop-poor or stop-rich composition, so ORFs are long or short
        weights = rng.choice([(1, 1, 1, 1), (3, 1, 1, 3), (1, 3, 3, 1)])
        s = rng.choices("ACGT", weights=weights, k=n)
        for j in range(n):
            r = rng.random()
            if r < 0.01:
                s[j] = "N"
            elif iupac and r < 0.03:
                s[j] = rng.choice("RYSWKMBDHV")
            if rng.random() < 0.05:
                s[j] = s[j].lower()
        seq = "".join(s)
        desc = rng.choice(["", " some description", " len=%d x" % n])
        width = rng.choice([60, 70, 1000000])
        lines = [seq[k : k + width] for k in range(0, len(seq), width)]
        recs.append(">r%d%s\n%s\n" % (i, desc, "\n".join(lines)))
        lens.append(("r%d" % i, n))
    return "".join(recs), lens


def settings(rng):
    find = rng.randint(0, 3)
    start = find in (1, 3)
    return {
        "find": find,
        "min": rng.choice([0, 1, 3, 6, 30, 31, 75, 300]),
        "max": rng.choice([1000000, 1000000, 300, 90, 600]),
        "table": rng.choice(SAME_STARTS if start else ALL_TABLES),
        "met": rng.random() < 0.8,
        "circular": rng.random() < 0.3,
        "reverse": rng.random() < 0.85,
    }


def place(start, end, n, reverse):
    """getorf's reported positions (getorf_WriteORF)."""
    s, e = start + 1, end + 1
    while s > n:
        s -= n
        e -= n
    if reverse:
        s, e = n - s + 1, n - e + 1
        while e > n:
            s -= n
            e -= n
        while e < 0 or s < 0:
            s += n
            e += n
    return s, e


def drop_stop_free(out, lens, st):
    """Leaves out the reports of stop-free circular frames where getorf and
    mmft differ on purpose (frame 3; nucleotide output), renumbering the
    rest of each record's ORFs."""
    if not st["circular"] or st["find"] not in (0, 2):
        return out
    frames = [0, 1, 2] if st["find"] == 2 else [2]
    drop = set()
    for name, n in lens:
        for rev in (False, True):
            for f in frames:
                s, e = place(f, 3 * n - 1, n, rev)
                drop.add((name, s, e, rev))
    keep, num, skip = [], {}, False
    for line in out.splitlines(keepends=True):
        if line.startswith(">"):
            m = re.match(r">(\S+)_(\d+) \[(-?\d+) - (-?\d+)\]", line)
            name, s, e = m.group(1), int(m.group(3)), int(m.group(4))
            rev = "(REVERSE SENSE)" in line
            skip = (name, s, e, rev) in drop
            if skip:
                continue
            num[name] = num.get(name, 0) + 1
            line = re.sub(r"^>(\S+)_\d+ ", ">%s_%d " % (name, num[name]), line)
        if not skip:
            keep.append(line)
    return "".join(keep)


COMP = str.maketrans("ACGTURYSWKMBDHVNacgturyswkmbdhvn", "TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn")


def codon_maps(work, tables):
    """{table: (EMBOSS map, mmft map)} of codon -> residue, for all IUPAC codons."""
    codons = ["".join(c) for c in itertools.product("ACGTRYSWKMBDHVN", repeat=3)]
    fa = os.path.join(work, "codons.fa")
    with open(fa, "w") as f:
        f.write(">all\n" + "".join(codons) + "\n")
    transeq = os.path.join(os.path.dirname(GETORF), "transeq")
    maps = {}
    for t in tables:
        e = subprocess.run([transeq, "-sequence", fa, "-outseq", "stdout", "-table", str(t),
                            "-frame", "1", "-auto"], capture_output=True, text=True, check=True).stdout
        m = subprocess.run([MMFT, "--quiet", "translate", "-w", "0", "-T", str(t or 1), fa],
                           capture_output=True, text=True, check=True).stdout
        e, m = "".join(e.splitlines()[1:]), m.splitlines()[1]
        assert len(e) == len(m) == len(codons)
        maps[t] = (dict(zip(codons, e)), dict(zip(codons, m)))
    return maps


def read_fasta(text):
    out, name = {}, None
    for l in text.splitlines():
        if l.startswith(">"):
            name = l[1:].split()[0]
            out[name] = []
        else:
            out[name].append(l.strip())
    return {k: "".join(v).upper().replace("U", "T") for k, v in out.items()}


def parse_orfs(text):
    r = []
    for blk in text.split(">")[1:]:
        h, *s = blk.split("\n")
        m = re.match(r"(\S+)_\d+ \[(-?\d+) - (-?\d+)\]", h)
        r.append(((m.group(1), int(m.group(2)), int(m.group(3)), "(REVERSE SENSE)" in h), "".join(s)))
    return r


def explain(gout, mout, fasta, st, maps):
    """True if every difference is down to codons EMBOSS and mmft translate
    differently (see the module notes)."""
    E, M = maps[st["table"]]
    seqs = read_fasta(fasta)
    nuc = st["find"] in (2, 3)
    circ = st["circular"]

    def strand(name, rev):
        s = seqs[name]
        return s[::-1].translate(COMP) if rev else s

    def codon(s, i):
        n = len(s)
        if circ:
            return "".join(s[(i + j) % n] for j in range(3)) if n else ""
        return s[i:i + 3] if 0 <= i and i + 3 <= n else ""

    def start0(name, s_rep, rev):
        n = len(seqs[name])
        i = (n - s_rep) if rev else (s_rep - 1)
        return i % n if circ and n else i

    def stop_differs(c):
        return len(c) == 3 and (E.get(c) == "*") != (M.get(c) == "*")

    def stop_both(c):
        return len(c) == 3 and E.get(c) == "*" and M.get(c) == "*"

    G, Mo = parse_orfs(gout), parse_orfs(mout)
    gk, mk = {k: v for k, v in G}, {k: v for k, v in Mo}
    # residues of ORFs both report
    for k in gk.keys() & mk.keys():
        a, b = gk[k], mk[k]
        if a == b:
            continue
        if nuc or len(a) != len(b):
            return False
        s = strand(k[0], k[3])
        i0 = start0(k[0], k[1], k[3])
        for j, (x, y) in enumerate(zip(a, b)):
            if x != y:
                c = codon(s, i0 + 3 * j)
                if not (E.get(c) == x and M.get(c) == y):
                    return False
    # ORFs only one tool reports
    for k in gk.keys() ^ mk.keys():
        s = strand(k[0], k[3])
        n = len(s)
        i0 = start0(k[0], k[1], k[3])
        e0 = (n - k[2]) if k[3] else (k[2] - 1)
        span = (e0 - i0) % n if circ and n else e0 - i0
        # back from the codon after the end to the last stop both see
        i, found = i0 + span + 1, False
        while i >= (i0 - 3 * n if circ else 0):
            c = codon(s, i)
            if stop_differs(c):
                found = True
                break
            if i < i0 and stop_both(c):
                break
            i -= 3
        if not found:
            return False
    return True


def run_getorf(fa, st):
    cmd = [GETORF, "-sequence", fa, "-outseq", "stdout", "-auto",
           "-find", str(st["find"]), "-minsize", str(st["min"]),
           "-maxsize", str(st["max"]), "-table", str(st["table"])]
    if not st["met"]:
        cmd.append("-nomethionine")
    if st["circular"]:
        cmd.append("-circular")
    if not st["reverse"]:
        cmd.append("-noreverse")
    p = subprocess.run(cmd, capture_output=True, text=True)
    out = "".join(
        (l.rstrip(" \n") + "\n") if l.startswith(">") else l
        for l in p.stdout.splitlines(keepends=True)
    )
    return cmd, p.returncode, out


def run_mmft(fa, st, threads):
    cmd = [MMFT, "--quiet", "-j", str(threads), "orfs", "-m", str(st["min"]),
           "-M", str(st["max"]), "-T", str(st["table"])]
    if st["find"] in (1, 3):
        cmd.append("-s")
    if st["find"] in (2, 3):
        cmd.append("-n")
    if not st["met"]:
        cmd.append("--no-met")
    if st["circular"]:
        cmd.append("-c")
    if not st["reverse"]:
        cmd.append("-F")
    cmd.append(fa)
    p = subprocess.run(cmd, capture_output=True, text=True)
    return cmd, p.returncode, p.stdout, p.stderr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--iters", type=int, default=200)
    ap.add_argument("--iupac", action="store_true")
    ap.add_argument("--keep", help="copy failing cases here")
    a = ap.parse_args()
    rng = random.Random(a.seed)
    work = tempfile.mkdtemp(prefix="orfs-")
    same = diff = orfs = explained = 0
    try:
        maps = codon_maps(work, ALL_TABLES) if a.iupac else None
        for it in range(a.iters):
            fa = os.path.join(work, "in.fa")
            text, lens = random_fasta(rng, a.iupac)
            with open(fa, "w") as f:
                f.write(text)
            st = settings(rng)
            if st["min"] > st["max"]:
                st["min"], st["max"] = st["max"], st["min"]
            gcmd, gcode, gout = run_getorf(fa, st)
            mcmd, mcode, mout, merr = run_mmft(fa, st, rng.choice([1, 4]))
            gout = drop_stop_free(gout, lens, st)
            mout = drop_stop_free(mout, lens, st)
            if mcode == 0 and gcode == 0 and gout == mout:
                same += 1
                orfs += mout.count(">")
                continue
            if maps and mcode == 0 and gcode == 0 and explain(gout, mout, text, st, maps):
                explained += 1
                continue
            diff += 1
            print(f"iter {it}: DIFFERENT {st}", file=sys.stderr)
            print("  " + " ".join(gcmd), file=sys.stderr)
            print("  " + " ".join(mcmd), merr.strip()[:200], file=sys.stderr)
            g, m = gout.splitlines(), mout.splitlines()
            for k in range(max(len(g), len(m))):
                x = g[k] if k < len(g) else "<none>"
                y = m[k] if k < len(m) else "<none>"
                if x != y:
                    print(f"  line {k + 1}: getorf {x[:90]!r}\n          mmft   {y[:90]!r}", file=sys.stderr)
                    break
            if a.keep:
                d = os.path.join(a.keep, f"seed{a.seed}-iter{it}")
                os.makedirs(d, exist_ok=True)
                shutil.copy(fa, d)
                with open(os.path.join(d, "cmds.txt"), "w") as f:
                    f.write(" ".join(gcmd) + "\n" + " ".join(mcmd) + "\n")
    finally:
        shutil.rmtree(work, ignore_errors=True)
    extra = f", {explained} explained by IUPAC codons" if maps else ""
    print(f"seed {a.seed}: {same + diff + explained} cases, {same} identical ({orfs} ORFs){extra}, {diff} different")
    sys.exit(1 if diff else 0)


if __name__ == "__main__":
    main()
