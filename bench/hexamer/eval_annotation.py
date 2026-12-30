#!/usr/bin/env python3
"""Scores hexamer segments on one sequence against its annotated CDS.

usage: eval_annotation.py FASTA CDS_GFF LABEL SEGMENTS...
  FASTA     the one sequence scanned (its length is all that is used)
  CDS_GFF   the CDS lines of its annotation (GFF3; phase in column 8)
  SEGMENTS  mmft hexamer output (GFF3, or --classic's 8 columns); its
            label is the file name

Each base is marked with the strand and reading frame of every CDS over it:
on the + strand a CDS's codons start at start+phase, on the - strand at
end-phase. A segment's frame is that of its first codon (start on +, end on
-), so a base counts as found in frame when a segment covers it in the
strand and frame of a CDS there. Prints one TSV line per file (header first):

  segments       segments reported
  covered_bp     bases in any segment
  in_cds         share of covered bases in a CDS (any strand or frame)
  in_frame       share of covered bases in a CDS in the segment's frame
  cds_found      share of CDS bases in a segment (any strand or frame)
  cds_in_frame   share of CDS bases in a segment in their frame
  exons_found    share of CDS pieces of >= 100 bp at least half covered
                 in frame (each distinct piece once, over all isoforms)
  segs_in_frame  share of segments with at least half their bases in a CDS
                 in their own strand and frame
  segs_misframed share of segments at least half in CDS, but not half in
                 their own strand and frame
"""
import os
import sys

# NumPy asks for huge pages for large arrays; on nodes with fragmented memory
# the kernel then stalls compacting it (minutes of system time), so don't
os.environ.setdefault("NUMPY_MADVISE_HUGEPAGE", "0")
import numpy as np  # noqa: E402

fa, gff, label = sys.argv[1:4]
n = sum(len(l.strip()) for l in open(fa) if not l.startswith(">"))
cds = np.zeros(n, dtype=np.uint8)
pieces = set()
for line in open(gff):
    f = line.rstrip("\n").split("\t")
    if len(f) < 8 or f[2] != "CDS":
        continue
    s, e, st, ph = int(f[3]), int(f[4]), f[6], int(f[7])
    bit = 1 << ((s + ph) % 3) if st == "+" else 8 << ((e - ph) % 3)
    cds[s - 1:e] |= bit
    pieces.add((s, e, bit))


def segments(path):
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) >= 8:
            yield int(f[3]), int(f[4]), f[6]


coding = cds != 0
n_coding = int(coding.sum())
c_coding = np.concatenate([[0], np.cumsum(coding, dtype=np.int64)])
c_bit = [np.concatenate([[0], np.cumsum((cds >> b) & 1, dtype=np.int64)]) for b in range(6)]
big = [p for p in pieces if p[1] - p[0] + 1 >= 100]
print("label\tfile\tsegments\tcovered_bp\tin_cds\tin_frame\tcds_found\tcds_in_frame\texons_found"
      "\tsegs_in_frame\tsegs_misframed")
for path in sys.argv[4:]:
    seg = np.zeros(n, dtype=np.uint8)
    k = framed = misframed = 0
    for s, e, st in segments(path):
        b = s % 3 if st == "+" else 3 + e % 3
        seg[s - 1:e] |= 1 << b
        k += 1
        if 2 * (c_bit[b][e] - c_bit[b][s - 1]) >= e - s + 1:
            framed += 1
        elif 2 * (c_coding[e] - c_coding[s - 1]) >= e - s + 1:
            misframed += 1
    covered = seg != 0
    right = (seg & cds) != 0
    cov, hit, ok = int(covered.sum()), int((covered & coding).sum()), int(right.sum())
    found = 0
    for b in range(6):
        c = np.concatenate([[0], np.cumsum((seg >> b) & 1, dtype=np.int64)])
        for s, e, bit in big:
            if bit == 1 << b and 2 * (c[e] - c[s - 1]) >= e - s + 1:
                found += 1
    share = lambda a, b: "%.3f" % (a / b) if b else "NA"
    print("\t".join([label, os.path.basename(path), str(k), str(cov), share(hit, cov), share(ok, cov),
                     share(hit, n_coding), share(ok, n_coding), share(found, len(big)),
                     share(framed, k), share(misframed, k)]))
