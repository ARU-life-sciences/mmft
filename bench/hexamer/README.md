# `mmft hextable` and `mmft hexamer` against Durbin's hexamer

`mmft hextable` and `mmft hexamer` port Richard Durbin's
[hexamer](https://github.com/richarddurbin/hexamer) (commit d337883, MIT;
LICENSE-hexamer). `hextable` writes hextable's table byte for byte.
`hexamer --classic` writes hexamer's output byte for byte. The only bugs it
fixes are the middle base of odd-length sequences and the input that
hexamer stops reading at. Default `hexamer` fixes the rest (listed in
`mmft hexamer -h`), so it is checked against an exact reference instead.

`build_ref.sh SRC OUT` builds the reference from a clone of hexamer: the two
programs as published and with two one-line fixes. `hexamer_b2`
complements the middle base of an odd-length sequence, which hexamer
leaves as it is. `hextable_b1` opens FILE2 for `-2`; hextable reads a
closed file there and crashes. It also writes two tables from
worm.coding: `worm.hex`, and `worm_n.hex` with `-n`.

`vs_hexamer.py` is a seeded differential test. Each case draws a random
FASTA: 1 to 5 records of 0 to 20,000 bases, with pieces of worm.coding
spliced in on either strand, N runs, lowercase and several line widths. It
also draws random settings: `-T` from -2 to 40, `-n`, `-S` and `-j` 1, 3
or 8. Half the cases compare `mmft hexamer --classic` with `hexamer_b2`,
byte for byte, on input hexamer reads correctly (ACGTN only, no empty
records, LF line ends). The other half compare default `mmft hexamer` with
the script's own implementation. That one finds the maximal segments by
Ruzzo and Tompa's algorithm in integer millionths of a bit, breaks at any
non-ACGT base, and writes GFF3. Those inputs also carry IUPAC codes, U,
CRLF line ends, empty records and names that need escaping in GFF3. Every
tenth case compares `mmft hextable` with `hextable_b1` on a random training
set, some with a `-2` background. `--big` adds a 3 Mb record, which mmft
scans one frame per thread, and checks that `-j 1` and `-j 8` agree.
`--emit TABLE FASTA T` prints the reference's own output; the golden
files of tests/hexamer.rs were made that way.

```sh
bench/hexamer/build_ref.sh hexamer-src target/hexref/ref
MMFT=target/release/mmft python3 bench/hexamer/vs_hexamer.py --ref target/hexref/ref --seed 1 --iters 300 --big
MMFT=target/release/mmft J=4 bench/hexamer/time_hexamer.sh target/hexref/ref genome.fa target/hexref/ref/worm.hex out/
python3 bench/hexamer/exact_scores.py worm.hex genome.fa hexamer.gff > exact.tsv   # hexamer's scores, re-added exactly
```

`time_hexamer.sh` times `hexamer_b2` and mmft on a genome and checks that
`--classic` matches it. `exact_scores.py` re-adds the scores of each
segment hexamer printed, exactly, to show what its single-precision sums
do.

`eval_genome.sh GENOME ANNOT TEST OUT` measures how well tables find
annotated coding sequence on a sequence held out of training. It trains
tables on the CDS of every other sequence: all genes (the longest
transcript of each, pseudogenes left out), seeded samples of 100 to 3,000
genes, and a `-2` table against the non-coding sequence. It then scans TEST
at `-T` 10 to 80, with `--best` at 10 to 40 (all genes and `-2`), and
`--classic` at 20 and 40. `eval_annotation.py` scores each run against
TEST's CDS, by base, by base in frame, by exon, and by segment (the share
mostly in a CDS's strand and frame, and mostly in a CDS but not). As a
control for chance, the script also scans TEST reversed but not
complemented, and `breakdown.tsv` says where the segments fall: over a CDS
on their strand, over one on the other strand only, or over none. The
results for *C. elegans* chromosome V are in
[docs/hexamer.md](../../docs/hexamer.md).

```sh
MMFT=target/release/mmft BEDTOOLS=bedtools J=4 EXCLUDE=NC_001328.1 TABLES=durbin=worm.hex \
  bench/hexamer/eval_genome.sh GCF_000002985.6_WBcel235_genomic.fna GCF_000002985.6_WBcel235_genomic.gff.gz NC_003283.11 out/
```

## Results (2026-12-29)

The random cases: 300 cases plus the 3 Mb record gave 156 classic and 148
default comparisons, and 30 tables. All were identical (1,190,177 output
lines). A 20 Mb random sequence (64% AT) with the worm table was identical
in both modes at `-T 20`: 658 segments with `--classic`, 1,511 by default.
mmft took 0.2 s on 8 threads; the Python reference took 73 s.

The genome was *Mastacembelus armatus* fMasArm1 (592 Mb, page-cached), with
the worm table at `-T 20`, on one LSF node. `--classic` was byte-identical
to hexamer, and `-j 1` was identical to `-j 4` in both modes.

| run | segments | time | max RSS |
|---|---:|---:|---:|
| hexamer (`hexamer_b2`) | 145,406 | 55.6 s | 362 MB |
| mmft `--classic`, 1 thread | 145,406 | 25.2 s | 131 MB |
| mmft `--classic`, 4 threads | 145,406 | 6.1 s | 411 MB |
| mmft, 1 thread | 289,287 | 29.1 s | 80 MB |
| mmft, 4 threads | 289,287 | 7.2 s | 143 MB |

The default mode reports twice as many segments, mostly because hexamer's
single-precision sums drift along each strand. `exact_scores.py` re-added
each of hexamer's 145,406 segments exactly (as hexamer reads them, N as C).
A quarter (36,390) score 20 bits or less, though printed over 20. 61% are
off by more than a bit, and the worst, an 18.8 kb segment printed as 2,400
bits, sums to 3,855. The error grows with the distance along the strand:

| distance along the strand | segments | off by > 1 bit | really <= 20 bits | largest error |
|---|---:|---:|---:|---:|
| 0-1 Mb | 25,842 | 3.7% | 1.5% | 39.5 |
| 1-5 Mb | 50,845 | 49.8% | 12.8% | 68.1 |
| 5-10 Mb | 54,636 | 88.9% | 43.8% | 873.4 |
| over 10 Mb | 14,083 | 93.8% | 39.6% | 1,455.2 |

Of the 25,986 hexamer segments that overlap no segment of the default mode,
25,983 score 20 or less when added exactly. The 168,546 default segments
that overlap none of hexamer's score over 20 exactly, so hexamer missed
them: by its segment rule (see below) or by its drifting sums. The table was a worm table on a
fish genome, so these are many weak segments; the drift is the same with
any table.

## Where the default output differs, and why

- **Segments.** hexamer reports a segment from a running minimum of the
  partial sums to the highest later point. Its rule misses a segment that
  starts above an earlier minimum and peaks below an earlier peak. mmft
  reports every maximal segment (Ruzzo and Tompa): a stretch that no
  extension or trimming makes score higher. On hexamer's own example (AH6
  with the worm table, `-T 20`) hexamer finds 83 segments. mmft finds 85;
  the two hexamer misses score 20.3 and 21.0.
- **Sums.** hexamer keeps single-precision running sums along each frame of
  a whole sequence. A segment's score is the difference of two large sums,
  so it loses precision as the sums grow. mmft adds the table's values
  exactly (in millionths of a bit) and prints them with four decimals.
- **Coordinates.** A segment covers every base of its hexamers. hexamer's
  forward segments end 2 bp short, and its reverse segments start 2 bp
  late.
- **Bases other than ACGT.** They end segments. hexamer reads N as C and
  stops reading the file at any other code, at a CRLF line end or at an
  empty record, without a word.
- **Output.** GFF3 with 9 columns, sorted by position, the sequence ID
  escaped as GFF3 requires. `-S` counts each covered base once; hexamer
  added the segments' lengths over all six frames.
