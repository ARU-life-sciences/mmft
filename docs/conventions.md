# Conventions

How mmft reads and writes: IDs, coordinates, line widths, formats and the rules each command follows.

- **IDs** are the header up to the first space or tab.
- **Region coordinates** are 1-based and inclusive (`chr1:1-1000`, commas
  allowed). A name containing `:` can be written `{NAME}` or
  `{NAME}:START-END`, and a region that could mean two sequences is an
  error, as in samtools. **BED** input and output is 0-based, half-open.
- **Line width:** records copied through unchanged keep their original lines.
  Changed or extracted sequences keep the input's line width, or the index's,
  unless `-w` is given.
- **File column:** per-record tables (`len`, `names`, `gc`, `comp`, `locate -c`) gain a
  leading file column when several files are given, or with `-H`. Per-file
  tables always have one. Stdin is labelled `-`.
- **GC%** is (G+C)/(A+C+G+T), so Ns don't pull it down. seqkit divides by the
  full length instead.
- **Progress:** while input files are read, stderr has a progress line (share
  of the input, rate, time left), redrawn twice a second on a terminal (not
  when the output goes to the same terminal) and every 30 s in a log file
  (`MM_PROGRESS_EVERY=SECONDS`). Runs under 2 s show none, and
  `MM_PROGRESS=never` turns it off.
- An index is used only if it is at least as new as the FASTA. A stale one
  gives a warning and is ignored, and so does a FASTQ index. Like samtools,
  `faidx` leaves empty sequences out of the `.fai`.
- A `>` only starts a record at the beginning of a line.
- **Spaces and tabs** in a FASTA sequence line are not bases, as in samtools:
  only printable characters other than space count. Lengths, statistics and
  extracted regions skip them, and `faidx` writes samtools' `.fai`. Records
  copied through unchanged keep them, as they keep `\r`; `-w` rewrites the
  lines without them. Spaces inside a line (not only at its end) put the
  bases where a `.fai` can't find them, so `faidx` refuses such a file.
- **FASTQ** in gives FASTQ out from the record commands (`grep`, `head`, `seq`,
  `reverse`, `sample`, `sort`, `dedup`, `rename`, `split`, `extract`, `windows`, `contigs`,
  `mask`, `dust -m`, `trim`, `interleave`, `deinterleave`);
  qualities follow cuts and reverse complements. `seq -a` writes FASTA.
- **GenBank/EMBL** records become `>ACCESSION.VERSION DEFINITION` with the
  sequence uppercased (as Biopython and NCBI write them). They can't be
  indexed; `mmft seq -o x.fa` converts once.
- **GFF3/GTF** (`features -G`): CDS lines are joined per parent transcript
  along its strand and the first piece's phase is dropped, so a CDS starts on
  a codon; transcripts are joined from their exons (or their CDS), with
  `CDS=START-END` in the description; records are named by transcript ID, as
  gffread names them. On the Ensembl and NCBI Arabidopsis annotations the
  CDS, proteins and transcripts are gffread's, except where gffread fails
  (trans-spliced organelle genes; it also treats UTRs with IDs as
  transcripts). Pieces on both strands (trans-splicing) are joined in file
  order, and pieces of a sequence with `Is_circular=true` may run across the
  origin. A line whose start is after its end is left out with a warning.
- **Circular coordinates:** with `extract -c`, a region may cross the origin as
  `START-END` with START after END (`ctg:150000-200`) or with END past the
  length (`ctg:154000-154600`, the GFF convention); headers use the first
  form. `locate --circular` and `windows -c --bed` give such regions a BED end
  past the length, which `extract -c -b` reads back.
- **Strand marks:** reverse-complemented pieces from `extract` and `faidx` get
  `/rc` after the name, as in samtools. `--mark-strand no` leaves names bare
  (handy with `-N`), and `--mark-strand sign` adds `(+)` or `(-)` to every
  piece, so `extract -b x.bed -N --mark-strand sign` names records as
  `bedtools getfasta -nameOnly -s` does.
- **DUST:** on A/C/G/T, `dust` finds exactly sdust's intervals, which are also
  dustmasker's. Any other base (N, IUPAC) ends a stretch: sdust's window runs
  on across gaps and can mask up to 64 bases of ordinary sequence after one,
  and dustmasker counts ambiguity codes as bases (so it masks most N runs).
  On fMasArm1, everything else dustmasker masks is the same.
- **AGP:** `agp` writes AGP 2.1. A gap is a run of at least 10 Ns by default,
  as with NCBI's `table2asn -gaps-min 10` and the gap counts of NCBI's
  Assembly resource; gap lines say `scaffold yes paired-ends`, NCBI's most
  common case (`-e proximity_ligation` for Hi-C). U gaps (unknown size) are
  100 long, as AGP 2.1 requires. `-c` also reports breaches of the spec that
  don't change the sequence, such as the ToL curation pipeline's 200-long U
  gaps and extra columns, or SALSA's trailing tabs and `yes` gaps with `na`
  evidence; `-b` builds such AGPs anyway.
- **Qualities** are Phred+33. A read's mean quality (`seq -Q`, `stats`
  mean_qual) is the Phred score of its mean error probability, as seqkit and
  NanoPlot compute it, not the mean of its scores.
- **Pairs:** `--pairs` (`seq`, `grep`, `head`, `sample`, `trim`) reads
  interleaved mates (R1, R2, R1, R2, ...), as `interleave` writes them, and
  keeps or drops both mates together. Mates must have the same ID but for a
  `/1` or `/2` at its end, and their number must be even; anything else is an
  error.
- `grep -p/-f` stops reading a file once every requested ID has been found,
  because IDs are assumed unique.

## gzip members

A gzip file is read as gzip reads it, members one after another, even when
BGZF and plain gzip are mixed (as `cat a.fa.gz b.fa.gz` gives when only one
was made with bgzip): BGZF blocks are inflated in parallel and any other
member in turn. Bytes after the last member that aren't gzip are ignored with
a warning, as gzip does, and a truncated file is an error that says where.
