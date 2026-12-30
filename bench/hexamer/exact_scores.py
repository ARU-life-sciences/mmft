#!/usr/bin/env python3
"""Exact scores of the segments in Durbin's hexamer output (or mmft --classic).

For each segment, adds up its hexamers' scores exactly (the table's three
decimals as integers) and prints: seq, start, end, strand, printed score,
exact score. hexamer reads N (and any other non-ACGT) as C, and so does this.

usage: exact_scores.py TABLE FASTA CLASSIC_GFF [SEQ ...]   (only these SEQs)
"""
import os
import sys
from decimal import Decimal

# NumPy asks for huge pages for large arrays; on nodes with fragmented memory
# the kernel then stalls compacting it (minutes of system time), so don't
os.environ.setdefault("NUMPY_MADVISE_HUGEPAGE", "0")
import numpy as np  # noqa: E402

tab_file, fa_file, gff_file = sys.argv[1:4]
only = set(sys.argv[4:])
tab = np.array([int(Decimal(t) * 1000) for t in open(tab_file).read().split()], dtype=np.int64)
assert len(tab) == 4096
conv = np.full(256, 1, dtype=np.int64)
for c, i in zip(b"ACGTacgt", [0, 1, 2, 3, 0, 1, 2, 3]):
    conv[c] = i

segs = {}
for line in open(gff_file):
    f = line.rstrip("\n").split("\t")
    if (not only or f[0] in only) and len(f) >= 7:
        segs.setdefault(f[0], []).append((int(f[3]), int(f[4]), f[6], f[5]))


def records(path):
    name, parts = None, []
    for line in open(path, "rb"):
        if line.startswith(b">"):
            if name is not None:
                yield name, b"".join(parts)
            name, parts = line[1:].split()[0].decode(), []
        else:
            parts.append(line.strip())
    if name is not None:
        yield name, b"".join(parts)


def prefix(x, off):
    """Running sums of the hexamers of x from off in codon steps: P[k] is the
    sum of the first k."""
    starts = np.arange(off, len(x) - 5, 3)
    idx = np.zeros(len(starts), dtype=np.int64)
    for j in range(6):
        idx = (idx << 2) | x[starts + j]
    return np.concatenate([[0], np.cumsum(tab[idx])])


for name, seq in records(fa_file):
    if name not in segs:
        continue
    s = conv[np.frombuffer(seq, dtype=np.uint8)]
    n = len(s)
    rc = 3 - s[::-1]
    P = {(st, off): prefix(s if st == "+" else rc, off) for st in "+-" for off in range(3)}
    out = []
    for x1, x2, st, printed in segs[name]:
        # hexamer's coordinates: forward x1 = i+off+1, x2 = mx+off+1; reverse
        # x1 = n-mx-off, x2 = n-i-off; the segment is the hexamers at strand
        # positions i-3 .. mx-3 - 3 (partial sums i..mx), i.e. codons from
        # strand position i-3+... ; with p = strand position of x1:
        if st == "+":
            a, b = x1 - 1, x2 - 1          # 0-based strand positions, first base / end
        else:
            a, b = n - x2, n - x1
        off = a % 3
        k0, k1 = (a - off) // 3, (b - off) // 3   # hexamers k0 .. k1-1
        exact = P[(st, off)][k1] - P[(st, off)][k0]
        out.append("%s\t%d\t%d\t%s\t%s\t%.3f\n" % (name, x1, x2, st, printed, exact / 1000))
    sys.stdout.write("".join(out))
