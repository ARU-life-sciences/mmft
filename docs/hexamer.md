# Finding coding sequence: `hextable` and `hexamer`

`mmft hextable` and `mmft hexamer` find stretches of DNA that read like the
coding sequence of a given species, in any of the six reading frames. They
port Richard Durbin's [hexamer](https://github.com/richarddurbin/hexamer),
written for the *C. elegans* genome project, and fix its bugs. Coding
sequence uses codons, and pairs of adjacent codons, at frequencies that
non-coding sequence does not, so a table of how often each hexamer (codon
pair) occurs in a species' genes scores any stretch of sequence for how
coding-like it is in each frame. `hextable` makes that table from a set of
coding sequences. `hexamer` adds up its scores along each frame and reports
the segments that score highly.

This is a quick, annotation-free look at where the coding sequence lies: in a
new assembly, in contigs or transcripts of unknown origin, or in a region
being checked by hand. It is not a gene finder. It knows nothing of start
codons, splice sites or gene structure, so a gene comes out as a set of
segments, roughly one per exon or long exon piece, each in its frame.

## Quick start

```sh
mmft features -G genome.fa annot.gff3 > cds.fa      # coding sequences in frame, from an annotation
mmft hextable cds.fa > sp.hex                       # the table; stderr says how good it is
mmft hexamer sp.hex asm.fa > coding.gff3            # segments over 20 bits, as GFF3
mmft hexamer --best sp.hex asm.fa > best.gff3       # only the best of overlapping segments
mmft hexamer -S sp.hex asm.fa                       # bases covered, per sequence
```

The table belongs to the species whose genes trained it, as codon usage
differs between species ([Making a good table](#making-a-good-table)).

From Rust, the library's `mmft::hexamer` module does the same in-process:
`Counts` and `Table::composition` (or `Table::ratio` for `-2`) make the
table, and `Scanner::segments` returns the segments `hexamer` writes, 0-based
and half-open, with their strand, frame and score. Its documentation on
docs.rs has examples.

## How it works

### The table

`hextable` reads coding sequences in frame, each starting at the first base
of its first codon. In each it counts the in-frame hexamers, codons 1 and 2,
then 2 and 3, and so on, leaving out the last codon, which is normally the
stop. Every one of the 4,096 hexamers starts from a count of 1, so that
none is impossible. A hexamer's score is then

    log2( its count / the mean count of the hexamers with the same base composition )

There are 84 compositions of six bases (for example two A, one C, three T),
and each hexamer is compared only with the others that share its
composition. Composition alone, such as GC content, therefore scores
nothing, and what scores is the order of the bases: which codons are used,
and which follow which. A hexamer that contains a stop codon of the genetic
code (in either of its codons) scores -100, so a segment never runs through
an in-frame stop.

The table is written as 4,096 numbers, 16 to a line, with three decimals:
hexamer AAAAAA first, then AAAAAC and so on to TTTTTT (A, C, G, T as 0 to 3,
the first base most significant). Durbin's hextable writes the same format
with `-o`, and the two programs read each other's tables.

Two variants change the score:

- `-2 FILE` scores each hexamer as log2 of its frequency in the coding
  sequences over its frequency in FILE, for example introns or intergenic
  sequence: a log-likelihood ratio of coding against that background. It
  uses composition too, so it relies on the background being like the
  non-coding sequence to be scanned. On *C. elegans* it gave much purer
  segments than the composition table (see the evaluation below).
- `-n` counts hexamers at every position rather than codon by codon, and
  gives stops no penalty: a table for sequence with no reading frame
  (Durbin's "noncoding"), to scan with `hexamer -n`, which steps one base
  at a time.

`--code N` takes the stop codons of NCBI genetic code N (default 1, the
standard code), for example `--code 5` for invertebrate mitochondrial
genes.

### Reading the training report

On stderr `hextable` says how informative the table is and scores every
training sequence with it, in frame. On 200 of hexamer's worm sequences:

```
mmft [0:00:00] training: 200 sequences, 22.3 k hexamers counted
mmft [0:00:00] hexamer table: 0.530 bits per codon in coding, -0.285 shuffled (stops left out); scores -4.07 to 3.29; 375 entries with a stop codon of code 1
mmft [0:00:00] training sequences scored in frame: 200 of 200 above 0 (100.0%), mean 75.94 bits per sequence, 0.682 per codon, from 0.64 to 247.38
```

The second line gives the mean score per codon expected in coding sequence
like the training set (0.530) and in the same sequence with its hexamers
shuffled within each composition (-0.285). The gap between the two is what
the table has to work with; for `-2` the second figure is the mean over the
background. The third line scores each training sequence in its own frame.
Almost all should score above 0. A sequence far below 0 has in-frame stops
(each costs 100 bits): a pseudogene, a CDS that is partial at its 5' end,
or one read in the wrong frame. Such sequences add noise to the table and
are better left out. With `--verbose` the report adds the information
content of the codons and hexamers and a histogram of the sequence scores.
`-s FILE` scores the sequences of FILE instead, for example held-out genes.

### Scanning

`hexamer` scores each sequence in six frames: three offsets on each strand.
Along a frame it steps a codon at a time, adding the score of the hexamer
that starts at each codon, and reports every maximal-scoring segment that
scores more than `-T` bits (default 20; hexamer's code also tests "more
than", though its README says "at least"). A maximal segment is one that no
extension or trimming makes score higher. They are found exactly, in linear
time, by Ruzzo and Tompa's algorithm (ISMB 1999), and the
table's values are added exactly, so a segment's score is the sum of its
hexamers' scores to the table's three decimals.

A hexamer with any base other than A, C, G or T (U counts as T) ends a
segment, so N runs and IUPAC codes break segments. Lowercase is read as
uppercase: soft-masking makes no difference. To keep repeats out, hard-mask
them first (`mmft mask -b repeats.bed --hard`).

Sequences are scanned on all threads, and a sequence of 1 Mb or more is
split by frame across threads, so one long chromosome also runs in
parallel. A 592 Mb genome took 29 s on one thread (80 MB) and 7 s on four
(143 MB).

Coding sequence scores in more than one frame and on both strands, so a
coding region usually has several overlapping segments. `--best` keeps one
segment per region: from the highest score down, a segment is dropped if a
segment already kept shares at least half of the shorter of the two, on
either strand and in any frame. Segments that overlap less than that, as
the segments of neighbouring exons often do at their ends, are both kept.
Use `--best` to call the strand and frame of coding regions or to count
them, and leave it off to measure how much sequence looks coding (see the
evaluation below for what it changes).

### Output

GFF3, one line per segment, sorted by start, end and strand:

```
##gff-version 3
AH6	hexamer	train.hex	78	389	25.4520	-	0	.
AH6	hexamer	train.hex	526	903	34.6640	+	0	.
AH6	hexamer	train.hex	552	938	46.3570	-	0	.
```

| column | value |
|---|---|
| 1 | sequence ID (escaped as GFF3 requires) |
| 2 | `hexamer` |
| 3 | `-F NAME`, by default the table's file name |
| 4, 5 | start and end, 1-based and inclusive, on the forward strand |
| 6 | score in bits |
| 7 | strand |
| 8 | phase: `0`, as a segment starts at the first base of a codon on its strand (`.` with `-n`) |
| 9 | `.` |

A segment covers every base of its hexamers, so it is a whole number of
codons long; on the minus strand its first codon is the three bases that
end at column 5. Segments in different frames and on different strands can
overlap, as coding sequence also scores on its other strand, unless
`--best` is given.

With `-S` the output is one line per sequence instead: `id`, `length`,
`segments`, `covered` (bases in at least one segment, counted once) and
`covered_pct`:

```
id	length	segments	covered	covered_pct
AH6	37801	57	11243	29.74
```

## Making a good table

The training sequences should be complete coding sequences of the species,
each starting at its first codon. From a genome and its annotation (GFF3 or
GTF), `mmft features -G` writes each transcript's CDS, spliced and in frame,
as gffread `-x` does. Three things are worth removing first; the commands
below follow `bench/hexamer/eval_genome.sh`, and on the annotation of
*C. elegans* chromosomes I to IV and X they make, byte for byte, the table
evaluated below.

- **Pseudogenes.** NCBI's GFF3 gives pseudogenes CDS lines (marked
  `pseudo=true`), and their stops are real. On *C. elegans* they made 6% of
  the training sequences score below 0 in their own frame, some by
  thousands of bits; without them 99.5% scored above 0 and the lowest was
  -25.
- **Isoforms.** All the transcripts of a gene count its shared exons several
  times; one per gene, the longest, is the cleaner set.
- **Partial CDS.** A CDS that starts with a partial codon (phase not 0) is
  read out of frame. The training report shows it, scoring far below 0.

```sh
awk -F'\t' '!($3 == "CDS" && /pseudo=true/)' annot.gff3 > coding.gff3
mmft features -G genome.fa coding.gff3 > cds.fa
# the longest transcript of each gene (gene= in the headers features writes)
mmft flatten cds.fa | paste - - | awk -F'\t' '
  { g = $1; if (match($1, / gene=[^ ]+/)) g = substr($1, RSTART + 6, RLENGTH - 6)
    if (length($2) > len[g]) { len[g] = length($2); h[g] = $1; s[g] = $2 } }
  END { for (g in h) { print h[g]; print s[g] } }' > train.fa
mmft hextable train.fa > sp.hex
```

A few hundred genes are enough: on *C. elegans* 300 genes did nearly as
well as 15,000 (see below). For a `-2` table, a background of the genome's
non-coding sequence (everything but the CDS) works well:

```sh
mmft len genome.fa | sort -k1,1 > genome.txt
awk -F'\t' -v OFS='\t' '$3 == "CDS" {print $1, $4 - 1, $5}' coding.gff3 | sort -k1,1 -k2,2n | bedtools merge > cds.bed
bedtools complement -i cds.bed -g genome.txt > noncoding.bed
mmft extract -b noncoding.bed genome.fa > noncoding.fa
mmft hextable -2 noncoding.fa train.fa > sp_llr.hex
```

To scan a genome with a table trained on its own annotation, as when
looking for genes the annotation lacks, there is no need to hold anything
out. To judge a table, train it without part of the genome and scan that
part, as below. How well a table from a related species works has not been
measured here; codon usage can differ even between close relatives, so the
training report on the target species' own genes (`-s`), if there are any,
is the first check.

## How well it works: *C. elegans* chromosome V

To see what the segments are and how to set `-T`, tables were trained on
the coding sequences of *C. elegans* chromosomes I to IV and X (WBcel235,
NCBI's RefSeq annotation: the longest transcript of each of 14,976 genes,
pseudogenes left out), and chromosome V (20.9 Mb, 5.6 Mb of it CDS) was
scanned and compared with its annotated CDS. A base counts as found when a
segment covers it, and as found in frame when the segment is in the strand
and reading frame of a CDS there. An exon counts as found when at least half
of it is covered in frame (CDS pieces of 100 bp or more). As a control for
chance, the same table scanned chromosome V reversed but not complemented:
the same composition and repeats, but no real codons.

| `-T` | segments | per Mb | per Mb by chance | bases covered | of them in CDS | in CDS, in frame | CDS bases found | in frame | exons found |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 313,185 | 14,968 | 3,284 | 15.9 Mb | 33% | 31% | 94.7% | 89.1% | 93.1% |
| 20 | 68,989 | 3,297 | 178 | 9.8 Mb | 47% | 45% | 82.5% | 78.3% | 77.6% |
| 30 | 23,824 | 1,139 | 46 | 6.1 Mb | 61% | 58% | 66.3% | 64.0% | 55.5% |
| 40 | 11,740 | 561 | 21 | 4.4 Mb | 68% | 67% | 53.0% | 51.7% | 38.5% |
| 60 | 4,681 | 224 | 7.7 | 2.6 Mb | 75% | 74% | 34.8% | 34.4% | 19.4% |
| 80 | 2,448 | 117 | 3.2 | 1.8 Mb | 77% | 76% | 24.5% | 24.2% | 11.1% |

At the default of 20 bits the segments find four-fifths of the coding bases
and of the exons, nearly all in the right frame. Fewer than half of the
bases they cover are annotated CDS, though, while the reversed chromosome
puts chance at only 5% of the segments. Of the 68,989 segments, 31% lie
over a CDS on their own strand and 20% over a CDS only on the other strand.
The other 49% touch no CDS; 22% of all segments lie inside a gene (in
introns or UTRs) and 7% in pseudogenes. So most segments outside the CDS
are coding-like sequence that the annotation does not count as CDS, or
coding sequence read on the wrong strand, rather than noise.

Coding sequence also scores on its other strand, as the reverse complement
of codon-biased sequence is itself biased. Where segments on the two
strands overlap, the one on the CDS's strand usually scores higher: of the
13,491 segments over a CDS only on its other strand, 11,400 (84%) are
outscored by a segment over them on the CDS's strand. `--best` keeps only
the best segment of a region, and here is what it does:

| table | `-T` | `--best` | segments | mostly in a CDS, its strand and frame | mostly in a CDS, other strand or frame | over a CDS only on its other strand | bases in CDS | CDS bases found | exons found |
|---|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
| all genes | 20 |  | 68,989 | 22.8% | 21.2% | 19.6% | 47.1% | 82.5% | 77.6% |
| all genes | 20 | yes | 39,763 | 36.4% | 6.2% | 7.5% | 48.5% | 81.0% | 72.1% |
| all genes | 40 |  | 11,740 | 60.2% | 10.0% | 9.2% | 68.1% | 53.0% | 38.5% |
| all genes | 40 | yes | 9,862 | 70.8% | 2.8% | 3.0% | 68.7% | 52.8% | 37.9% |
| all genes, `-2` | 20 |  | 61,049 | 26.4% | 43.6% | 30.7% | 66.6% | 76.0% | 73.8% |
| all genes, `-2` | 20 | yes | 26,645 | 56.0% | 8.4% | 7.0% | 68.4% | 74.9% | 68.9% |
| all genes, `-2` | 40 |  | 14,324 | 55.3% | 28.0% | 19.8% | 78.3% | 52.6% | 41.3% |
| all genes, `-2` | 40 | yes | 9,649 | 80.0% | 3.2% | 2.3% | 79.0% | 52.4% | 40.2% |

"Mostly" is at least half of a segment's bases. At 20 bits `--best` drops
42% of the segments but only 1.5 points of the coding bases found, and the
segments lying mostly in a CDS on the wrong strand or frame fall from a
fifth to 6%. It costs 5.5 points of the exons, as a segment is dropped
whenever a higher-scoring one overlaps half of it, even one on the wrong
strand or frame. The bases covered outside CDS fall only from 5.2 to
4.8 Mb.

The threshold therefore trades coverage for purity. 20 bits finds most of
the coding sequence, which suits estimating coding content or looking for
genes an annotation lacks. 40 bits gives a cleaner set, two-thirds of it
CDS and 65% of the segments on a CDS's strand, at the cost of half the
coding bases. Scores are in the table's bits, so what a threshold means
depends on the table, and chance segments grow with the length scanned
(here about 180 per Mb over 20 bits).

How the table was made matters less than the threshold, except for `-2`:

| table, at `-T 20` | bases in CDS | in frame | CDS bases found | exons found |
|---|---:|---:|---:|---:|
| all 14,976 genes | 47.1% | 44.7% | 82.5% | 77.6% |
| 3,000 genes | 47.3% | 44.8% | 82.3% | 77.2% |
| 1,000 genes | 47.7% | 45.2% | 81.5% | 76.3% |
| 300 genes | 47.3% | 44.8% | 81.0% | 75.2% |
| 100 genes | 48.6% | 45.9% | 76.0% | 69.7% |
| all genes, `-2` against non-coding sequence | 66.6% | 64.2% | 76.0% | 73.8% |
| Durbin's worm.hex (926 sequences) | 53.3% | 50.1% | 72.3% | 66.5% |
| all genes, `--classic` | 49.4% | 40.1% | 58.3% | 41.2% |

A few hundred genes make nearly as good a table as fifteen thousand; a
hundred lose about six points. The `-2` table, against the non-coding
sequence of the training chromosomes (all but their CDS), is far purer. At
20 bits it finds 76% of the coding bases, between the composition table's
83% at 20 bits and 66% at 30, yet two-thirds of what it covers is CDS, more
than the composition table reaches even at 30 bits (61%). Where a non-coding
background is at hand, it is the better choice, though more of its
segments lie on the other strand of a CDS (31% at 20 bits, against 20%), so
`--best` matters more with it: with both, 56% of the segments at 20 bits
lie mostly in a CDS in its strand and frame, and 80% at 40 bits. `--classic`, with
hexamer's segment rule and single-precision sums, finds only 58% of the
coding bases and 41% of the exons at 20 bits, against 83% and 78%.

`bench/hexamer/eval_genome.sh` reproduces all of this for any genome with
an annotation (`bench/hexamer/README.md`).

## Differences from Durbin's hexamer

`mmft hextable` writes hextable's tables byte for byte, and `mmft hexamer
--classic` writes hexamer's output byte for byte, so earlier results can be
reproduced. The default output fixes hexamer's bugs:

- **Single-precision sums.** hexamer keeps a running sum along each frame
  of a whole sequence in single precision and takes a segment's score as
  the difference of two such sums, which loses precision as the sums grow.
  On a 592 Mb fish genome with the worm table, a quarter of the segments it
  reported over 20 bits scored 20 or less when added exactly, and past 5 Mb
  along a strand 90% were off by more than a bit (the worst by 1,455 bits).
  Even in the first megabase along a strand 3.7% were.
- **Missed segments.** hexamer reports a segment from each new low of the
  running sum to the highest point after it. That misses a segment that
  starts above an earlier low and peaks below an earlier peak, 2 of 85 over
  20 bits on hexamer's own example.
- **Odd-length sequences.** hexamer left the middle base of an odd-length
  sequence uncomplemented on the reverse strand, so the reverse frames near
  it were scored on the wrong base.
- **Input.** hexamer read N as C and stopped reading at any other IUPAC
  code, at a CRLF line end or at an empty sequence, dropping the rest of
  the file without a word. mmft reads FASTA, FASTQ and GenBank/EMBL, plain
  or compressed, and ends segments at non-ACGT bases.
- **Coordinates.** hexamer's forward segments ended 2 bp short and its
  reverse segments started 2 bp late, leaving out the last codon's bases.
- **Output.** hexamer wrote 8 columns, not valid GFF3, frame by frame
  rather than by position. Its `-S`
  added up segment lengths over all six frames, which can exceed the
  sequence length; mmft counts each covered base once.
- **hextable.** `-2` read from a file it had already closed and crashed. It
  stopped at the first N, IUPAC code or CRLF in a training sequence, and
  took at most 1,000 sequences. `-n` counted only codon pairs in frame,
  though hexamer `-n` scans every position. Its report printed half the
  bits per codon and called them bits per triplet.

`--classic` keeps hexamer's segment rule, its single-precision sums, N read
as C, its coordinates, order and 8 columns, and its `-S`; it fixes only the
middle base and the input reading. Its default `-T` is 20 too, where
hexamer's own default is 0.

[bench/hexamer/](../bench/hexamer/README.md) has the scripts that check all
this against hexamer and an independent exact implementation, and time
them.

## Credit

hexamer and hextable are by Richard Durbin (Copyright (c) 1993-2021
Richard Durbin, Wellcome Sanger Institute; MIT, see
[LICENSE-hexamer](../LICENSE-hexamer)). The example data in
`tests/data/hexamer` (AH6.dna and 200 of worm.coding's sequences) come from
its repository.
