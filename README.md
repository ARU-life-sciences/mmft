# mmft: a minimal, fast FASTA toolkit

`mmft` started as my minimal fasta toolkit; now it's about as fast as it can
be (e.g. than `seqkit` and `samtools` for equivalent tasks), having
been aggressively optimised. In short, `mmft`:

- Reads FASTA, 4-line FASTQ and **GenBank/EMBL** from files or stdin, **plain,
  gzip, BGZF or zstd**, detected from the bytes rather than the file name. Record
  commands write FASTQ back out for FASTQ input; GenBank/EMBL are read as FASTA,
  and `features` pulls out their annotated genes.
- Knows about **circular sequences** (organelles, plasmids): regions and motif
  hits across the origin, and rotation to a new start.
- BGZF (what `bgzip` and ToL/INSDC releases use) is **decompressed on several
  threads** with libdeflate, and so are plain gzip files (NCBI, ENA/SRA).
- Uses **`.fai`/`.gzi` indexes** when they exist and are fresh: `len`/`names`/
  `num`/`n50` read only the index, and `extract` seeks straight to the bytes it
  needs, even inside a `.fa.gz`.
- Writes **BGZF** when the output name ends in `.gz`, so output can be indexed
  with `mmft faidx` or `samtools faidx`.
- Output is tab-separated (or BED). 

## Install

```sh
cargo install --path .
```

## Speed

In brief, with the input page-cached on an 8-thread share of a farm node:

| compared with | task | mmft is |
|---|---|---:|
| seqkit 2.10 | reports on a 600 Mb genome (lengths, stats) | 24-100x faster |
| samtools 1.21 | building `.fai` / `.gzi` | 15-30x faster |
| seqtk 1.4 | reports / transforms on the same genome | 16-100x / 3-12x faster |
| FasterFASTA | 22 FASTA and FASTQ tasks (stats, FASTQ to FASTA, reverse complement, dedup, sample) | faster on all 22: 1.2-20x, typically 2x |
| needletail 0.6 | reading records from Rust ([Library](#library)) | 1.1-3x on one thread, 6-34x on eight |

FasterFASTA was run on 1.18M E. coli reads (plain, gzip and BGZF), 8M
150 bp reads, the genome and Swiss-Prot, and gave the same output as mmft.
With one thread each mmft was faster on all 22 tasks too (1.5-17x), and
`dedup` used 114-168 MB of memory where FasterFASTA used 0.7-1.1 GB. The
details:

600 Mb fish genome (`fMasArm1`, 123 sequences, 80-column lines), page-cached,
on an 8-thread share of a shared farm node, compared with mmft 0.3.2, seqkit
2.10 and samtools 1.21:

| task | mmft | mmft 0.3.2 | seqkit / samtools / others |
|---|---:|---:|---:|
| lengths, plain FASTA | 0.03 s | 0.96 s | 0.72 s (`seqkit fx2tab -nl`) |
| assembly stats, plain FASTA | 0.04 s | 4.2 s | 4.1 s (`seqkit stats -a`) |
| GC per record | 0.04 s | 4.1 s | |
| assembly stats, BGZF `.fa.gz` | 0.14 s | no gzip | 8.9 s (`seqkit stats -a -j 4`) |
| build `.fai`, plain FASTA | 0.05 s | | 1.5 s (`samtools faidx`) |
| build `.fai` + `.gzi`, BGZF | 0.17 s | | 2.5 s (`samtools faidx`) |
| 8,720 regions from BGZF | 0.43 s | | 0.66 s (`samtools faidx -r`) |
| reverse complement | 0.18 s | 1.56 s | 2.45 s (`seqkit seq -rp`) |
| six-frame translation | 0.74 s | | |
| motif count, both strands | 0.17 s | | |
| regex on headers | 0.14 s | 0.94 s | |
| sort by length | 0.19 s | | |
| remove duplicate sequences | 0.36 s | | |
| low-complexity regions (DUST) | 5.5 s | | 95 s (`sdust`), 126 s (`dustmasker`) |
| soft-mask 845k BED regions | 0.81 s | | 3.9 s (`bedtools maskfasta -soft`) |

On a 14 Gb genome stored as a 4.5 GB BGZF release on Lustre (`dmAdoAnnu1`),
`mmft -j 8 stats` takes 4.9 s using 118 MB of memory. With its index,
`mmft len` takes 0.05 s and extracting 1 Mb from the middle takes 0.1 s.

On 8 million 150 bp reads (a 2.6 GB FASTQ), `stats` takes 0.8 s (4.1 s in
0.4.0), `comp` 3.1 s (10.7 s), `dust` 7.9 s (`sdust`: 139 s), FASTQ to FASTA
0.32 s (1.8 s) and `grep -f` with 200,000 IDs 1.5 s (5.4 s).

Where the speed comes from:

- Every command that reads whole files uses every thread. Reports (`len`,
  `stats`, `gc`, `comp`, `gaps`, `faidx`) cut the input into chunks at
  arbitrary bytes, summarise each chunk on its own, and stitch the
  summaries into records; for BGZF this happens in the threads that inflate
  the blocks. FASTQ chunks are parsed record by record from a guessed first
  record, and the merge checks every guess, so a wrong one costs time, never
  results. Sequence transforms (`seq`, `reverse`, `translate`, `locate`)
  cut records into 1 MiB pieces, so even one chromosome is spread over
  every core, and are written in order.
- The parser finds records with SIMD and hands out slices of its buffer
  (or of the memory-mapped file) rather than copying them. Pages already
  read are released, so memory stays small.
- Sequence is handled in 64 KiB pieces that stay in cache from reading to
  writing. Newline stripping, base counting, reverse complement, motif
  matching and line finding are AVX2 kernels.
- Output bypasses Rust's line-buffered stdout.

Plain (non-BGZF) gzip files are decompressed on several threads too, as
rapidgzip does: each thread guesses where a deflate block starts in its part
of the file and decodes it without the 32 KiB before it, and the guesses are
checked in order, so the output is always gzip's (a wrong guess costs time,
never results). `stats` on the 600 Mb genome as plain gzip (`pigz -6`, 188
MB) takes 1.5 s on one thread, 0.56 s on 4 and 0.37 s on 8 (1.8 s in 0.5.1,
`pigz -dc` 2.3 s, rapidgzip `-P 8` 0.30 s just to decompress); on 1.18M E.
coli reads as served by ENA (`.fastq.gz`, 134 MB), 0.37 s on 8 threads
instead of 1.5 s. It costs memory: 190 MB for the genome and 300 MB for the
reads on 8 threads (30 and 70 MB on one). Gzip from stdin is still read on
one thread. zstd input is read on one thread, at libzstd's speed (1.2 s for
the genome).

A gzip file is read as gzip reads it, members one after another, even when
BGZF and plain gzip are mixed (as `cat a.fa.gz b.fa.gz` gives when only one
was made with bgzip): BGZF blocks are inflated in parallel and any other
member in turn. Bytes after the last member that aren't gzip are ignored with
a warning, as gzip does, and a truncated file is an error that says where.

## Commands

`mmft <command> -h` gives a command's options and examples.

| command | what it does |
|---|---|
| **Reports** | |
| `len` | ID and length of every sequence (from the `.fai` if fresh) |
| `names` | IDs, or full headers with `-f` |
| `num` (`count`) | records and total bases per file |
| `n50` | N50 per file |
| `stats` | per file: count, total, GC%, N%, min/max, N50/L50, auN, N90/L90, contig count/N50/L50 (split at N runs, `-g`), gap count, soft-masked %; FASTQ: Q20 %, Q30 %, mean quality; `-T` for one metric per line |
| `gc` | GC fraction per record |
| `comp` | per record: length, A C G T N other, GC%, soft-masked % |
| `gaps` | N runs as BED (`-m` minimum length) |
| `dust` | low-complexity regions (symmetric DUST, sdust's algorithm; `-W 64 -t 20`) as BED, or the sequences soft-masked (`-m`) or hard-masked (`--hard`) |
| `locate` | motif hits as BED6, both strands, IUPAC codes, overlapping; `-c` counts; `--circular` also across the origin |
| `telomere` | telomeric repeat counts at each end (known motifs or `-m`) |
| `skew` | GC skew and cumulative skew in windows |
| **Records** | |
| `extract` (`subseq`) | regions: `NAME`, `NAME:START-END`, `-R` region file, `-b` BED (strand-aware), `-r START-END` from every record, `--rc` (`--mark-strand rc\|no\|sign` sets the header mark); `-f N` flanks, `-e N` the first and last N bases of each sequence, `-c` circular (regions across the origin); FASTQ keeps qualities |
| `faidx` (`index`) | write a samtools-compatible `.fai` (+ `.gzi` for BGZF); with regions, extract them |
| `contigs` (`cutn`) | split sequences into contigs at runs of `-g N` Ns (default 1), named `ID:START-END`; `-m` minimum length, `--bed` coordinates only (seqtk `cutN` with exact N runs) |
| `agp` | AGP 2.1 of a scaffolded FASTA: components between runs of at least `-g 10` Ns, named `ID:START-END` (`--contigs FILE` writes them too); `-u` makes 100-N runs U gaps, `-e` sets the linkage evidence; `-b X.agp` builds the scaffolds from an AGP and its components; `-c X.agp` checks an AGP against its FASTA (and components), listing problems by line |
| `windows` (`sliding`) | windows of `-W N` bases every `-s N` (overlapping or not) as sequences, or `--bed`; `-F` full-size only, `-c` circular (across the origin); FASTQ keeps qualities |
| `mask` | mask BED regions (`-b`), or the soft-masked bases (`--lower`): lowercase, or `--hard` N (`--char C`); `-v` masks the rest; keeps the line layout; FASTQ keeps qualities |
| `grep` | records by ID (`-p a,b`, `-f ids.txt`) and/or header regex (`-r`); `-v`, `-c`; `--pairs` keeps pairs where either mate matches |
| `filter`, `regex` | shorthands for `grep -f` and `grep -r` |
| `seq` | rewrap (`-w`, `0` = one line), upper/lower case, reverse-complement, length filters (`-m`/`-M`), ID only (`-i`), remove gaps (`-g`), FASTQ to FASTA (`-a`), mean quality filter (`-Q`); `--pairs` keeps pairs whose mates both pass |
| `wrap` | rewrite every sequence at `-w N` bases per line (default 60) |
| `flatten` (`unwrap`) | every sequence on one line |
| `reverse` (`revcomp`, `rc`) | reverse-complement (IUPAC aware) |
| `translate` | any frames (`-f 1,-1` or `-f 6`), NCBI genetic codes (`-T 5`; `--list-tables`), ambiguous codons resolved where possible (GCN → A), `-x` drops a final stop |
| `orfs` | open reading frames on both strands as EMBOSS getorf finds them (byte-identical output): stop to stop or start to stop (`-s`), as proteins, nucleotides (`-n`) or BED (`-b`); lengths in nucleotides (`-m 300`), NCBI codes with their start codons (`-T 11`), circular sequences (`-c`) |
| `head` | first N records (`--pairs`: pairs) |
| `trim` | trim reads: low-quality ends (`-q 20` or `-q 10,20`, cutadapt's BWA algorithm), fixed bases (`-b`/`-e`), then drop short reads (`-m`); `--pairs` |
| `interleave` | two files of mates (R1, R2) into one interleaved stream, checking the mates' IDs |
| `deinterleave` | interleaved pairs into two files (`-1`, `-2`; `.gz` gives BGZF) |
| `rename` | two-column map (`-m`), prefix (`-p`), numbering (`-N`), drop descriptions (`-i`), regex replacement in headers (`-e REGEX -r STR`, with `$1` and `{nr}`) |
| `sample` | `-n` records, `-p` fraction or `-s` total bases; seeded and reproducible; `--pairs` samples pairs |
| `sort` | longest first, or by name in natural order (`-n`), `-r` reverses |
| `dedup` | drop repeated sequences (case-insensitive; `-b` both strands) or IDs (`-n`) |
| `merge` | concatenate all records into one, `-p` Ns between them, `-t` prints where each starts |
| `split` | files of `-n` records, `-p` equal parts, or one per record (`-i`); `-z` writes BGZF |
| `min` | rotate circular sequences to the minimal rotation over both strands |
| `rotate` | rotate circular sequences to start at a position (`-p`), the first match of a motif (`-m`, `-b` either strand), or per-sequence starts (`-f ID POS [STRAND]`); `-t` reports the moves |
| **Annotation** | |
| `features` (`feat`) | GenBank/EMBL feature sequences by type (`-t CDS,tRNA`) and gene (`-g rbcL`): joins, complements and origin-spanning locations; proteins from `/translation` (`-p`) or translated (`--translate`, honours `/codon_start` and `/transl_table`); `-l` lists features as a table. GFF3 or GTF with a genome (`-G genome.fa.gz`): spliced CDS per transcript (as `gffread -x`), proteins (`-p`, `gffread -y`), transcripts from their exons (`-t exon`, `gffread -w`), genes and other features as their span |

Options shared by every command:

- `-j N` sets the number of threads. By default it is
  `$LSB_DJOB_NUMPROC` inside an LSF job, else up to 8.
- `-o FILE` writes there instead of stdout; a name ending `.gz` or `.bgz`
  gives BGZF.
- `--no-index` ignores `.fai`/`.gzi` files.
- `--quiet`, `--verbose` and `--log FILE` set what goes to stderr (below).

stderr is the run log, as in the other mm* tools (mm-io's conventions):
stdout stays data. A run starts with a line giving the command, its start
time (UTC), the threads and the input files with their sizes, and ends with
a summary of its wall time, CPU time and peak memory, which is the number to
size an LSF job's memory from. In between are reports (`mmft [0:00:00]
dropped 3 duplicate record(s)`) and warnings (`mmft: warning: ...`); an
error comes after the summary as `mmft: error: ...`, with exit status 1.
`--quiet` (or `MM_LOG=quiet`) leaves only warnings and errors: use it when a
script reads stderr, as for the tables `rotate -t` and `merge -t` print there. `--verbose` adds details, and
`--log FILE` writes everything, with clock times, to FILE, starting with the
mm-io provenance record. The flags are long only: `-v` and `-q` keep their
meanings (`grep -v`, `trim -q`).

## Conventions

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

## Examples

```sh
mmft stats asm.fa.gz                          # contiguity, gaps, GC, masking
mmft len asm.fa.gz | sort -k2,2nr | head -5   # five longest sequences
mmft extract asm.fa.gz chr1:1-1000 chrM       # regions, fast with .fai/.gzi
mmft extract -b genes.bed -N genome.fa        # BED regions named by column 4
mmft windows -W 100k -s 50k asm.fa.gz         # 100 kb windows every 50 kb (seqkit sliding)
mmft windows -W 10k --bed asm.fa.gz           # the same as BED, from the .fai alone
mmft grep -f ids.txt -v reads.fq.gz           # drop listed reads (FASTQ stays FASTQ)
mmft dust asm.fa > dust.bed                   # low-complexity regions (sdust, dustmasker)
mmft mask -b repeats.bed --hard asm.fa        # hard-mask repeats; --lower --hard: soft to N
mmft seq -m 1000 -i -w 0 asm.fa               # >= 1 kb, bare IDs, one line each
mmft trim -q 20 -m 50 reads.fq.gz             # 3' ends below Q20 off, then >= 50 bases (cutadapt -q)
mmft interleave r1.fq.gz r2.fq.gz | mmft seq --pairs -Q 25 | mmft deinterleave -1 o1.fq -2 o2.fq
mmft wrap asm.fa > wrapped.fa                 # 60 bases per line (-w 80 for 80)
mmft flatten asm.fa.gz | paste - - | head     # one line each: ID and sequence side by side
mmft translate -T 5 -x cds.fa                 # invertebrate mitochondrial code
mmft orfs -s -m 300 asm.fa > orfs.faa         # ATG-to-stop ORFs of >= 100 codons (getorf -find 1)
mmft locate -p TTAGGG -c asm.fa               # telomere motif counts
mmft sort -o sorted.fa.gz asm.fa && mmft faidx sorted.fa.gz
zcat ncbi.fna.gz | mmft seq -o asm.fa.gz      # plain gzip -> indexable BGZF
mmft extract -e 20k asm.fa.gz                 # first and last 20 kb of each sequence
mmft extract -b hits.bed -f 5k -N asm.fa      # BED hits with 5 kb of flank
mmft extract -c mito.fa ctg1:367000-2000      # across the origin of a circular contig
mmft rotate -m ATGACCATG -b -t mito.fa 2> moved.tsv   # start at a gene, either strand
mmft features -p -g clpP refs/*.gb > clpP.faa # one gene's proteins from GenBank files
mmft features -t all -l NC_000932.1.gb        # every feature as a table
mmft features -G asm.fa.gz -p ann.gff3        # proteins of every transcript (gffread -y)
mmft seq ref.gb > ref.fa                      # GenBank to FASTA
```

### Statistics in windows

`windows` writes each window as a record named `ID:START-END`, so any
per-record command gives one row per window. `windows --bed` lists the same
windows in the same order, so pasting the two gives BED columns, as in a
bedGraph.

```sh
mmft windows -W 10k asm.fa.gz | mmft comp     # A C G T N counts, GC%, masked % per 10 kb
mmft windows -W 10k asm.fa.gz | mmft gc       # GC fraction per window
paste <(mmft windows -W 10k --bed asm.fa.gz) \
      <(mmft windows -W 10k asm.fa.gz | mmft gc | cut -f2) > gc.bedgraph
mmft windows -W 1M asm.fa.gz | mmft locate -p TTAGGG -c   # telomere repeats per Mb
mmft windows -W 1k asm.fa.gz | mmft locate -p CG -c       # CpG sites per kb
mmft windows -W 500 -s 100 -c mito.fa | mmft gc           # sliding, across the origin
mmft skew -w 10000 asm.fa.gz                  # GC skew and cumulative skew
```

GC fraction, GC and AT skew, Shannon entropy, and the proportions of each base,
of Ns and of soft-masked bases all follow from the `comp` counts. They match
[fasta_windows](https://github.com/tolkit/fasta_windows) in every window of a
609 Mb assembly. fasta_windows also gives k-mer counts and diversities and CTW
compressibility per window, and it reads its input with mmft.

## Library

mmft's readers are a Rust library too: `mmft::open` and `Reader` read
records in order (from the memory map or buffer, without copying;
`open_with_threads` sets how many threads inflate BGZF);
`mmft::fastq_map` runs a function on every read on all threads and hands the
results back in order (`fastq_records` is its full form);
`mmft::fasta_pieces` hands FASTA records to every thread in pieces, so even
one chromosome is read on all of them; `mmft::scan`
summarises every record (length, composition, N runs) on all threads;
`Indexed` reads regions such as `chr1:1001-2000` through `.fai`/`.gzi`, and
`io::bgzf::RandomReader` reads BGZF by the virtual offsets of a tabix or CSI
index; `OpenOptions` opens files with a progress hook, which is passed each
file's new bytes as they are read (compressed bytes for gzip and BGZF), for a
progress bar; `Out` writes FASTA, FASTQ or BGZF (BGZF with mm-io's parallel writer,
`mmio::bgzf`); `seq`, `translate` and `Dust` hold
the sequence kernels. Malformed input is a `ParseError` (what and where)
inside the `anyhow::Error`. Paths can be given as strings, `&Path` or
`PathBuf`, with `-` for stdin; every `threads` argument takes 0 for the default.
The library needs none of the command's dependencies (add
`features = ["zstd"]` to read zstd):

```toml
[dependencies]
mmft = { version = "0.8", default-features = false }
```

```rust
let mut r = mmft::open("reads.fq.gz")?;
while let Some(rec) = r.next()? {
    let gc = rec.bases().iter().filter(|&&b| b == b'G' || b == b'C').count();
    println!("{}\t{}\t{gc}", String::from_utf8_lossy(rec.id()), rec.seq_len());
}
```

Against needletail 0.6, counting G and C in every record's sequence without
line breaks (needletail's `seq()`, mmft's `bases()`; `scan` from its base
composition), 8 threads where parallel:

| input | needletail | `Reader` | `fastq_map` | `scan` |
|---|---:|---:|---:|---:|
| FASTQ, 1.18M E. coli reads | 0.45 s | 0.42 s | 0.07 s | 0.10 s |
| FASTQ, 8M reads (2.6 GB) | 1.92 s | 1.79 s | 0.28 s | 0.42 s |
| the same, BGZF | 6.06 s | 1.97 s | 0.66 s | 0.69 s |
| E. coli reads, plain gzip | 1.24 s | 0.42 s | 0.32 s | 0.36 s |
| FASTA, 600 Mb genome | 1.15 s | 0.88 s | | 0.03 s |
| FASTA, Swiss-Prot | 0.36 s | 0.34 s | | 0.04 s |

The crate documentation (`cargo doc --open --no-default-features`) has an
example for each.

## Changes in 0.4.0

0.4 is a rewrite with its own parser and I/O; noodles is no longer used. The
breaking changes are:

- `len` prints `ID, length`, adding a file column only for several files or
  `-H`. `-e`/`-l` have moved to `mmft seq -m/-M`.
- `gc` prints `ID, GC fraction` over A+C+G+T. `stats` GC% is over A+C+G+T,
  and new columns are appended after `auN`.
- File labels are paths as given, not basenames.
- `extract` headers are `ID:START-END`. `filter` no longer edits
  descriptions. `trans` is now `translate -f 6`, with `_frame=N` added to IDs.
- `sample -s` counts bases and the RNG is seeded (`--seed`, default 11).
- `reverse` complements IUPAC codes (R↔Y, K↔M, …), and `telomere` matches
  soft-masked repeats.
- Sequence output keeps the input's line width.

## License

MIT
