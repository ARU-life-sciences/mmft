# Commands

Every mmft command, the options they share, the run log on stderr, and examples.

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
| `hextable` | a coding hexamer table (Durbin's hextable, byte-identical): from coding sequences in frame, log2 of each in-frame hexamer's count over the mean of hexamers with the same composition, stops -100; `-2 FILE` log-likelihood against FILE's hexamers instead, `-n` every position, `--code` the stops of another NCBI code; stderr scores each training sequence |
| `hexamer` | likely coding segments: in six frames, every maximal-scoring run of hexamer scores over `-T` bits (default 20), exact (Ruzzo-Tompa) and summed exactly, as GFF3; N breaks segments; `-S` bases covered per sequence, `-n` with a `hextable -n` table; `--best` only the best of overlapping segments; `--classic` writes Durbin's hexamer output byte for byte; guide in [hexamer.md](hexamer.md) |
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

## The run log (stderr)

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
mmft hextable cds.fa > sp.hex                 # coding hexamer table from CDS in frame
mmft hexamer -T 40 sp.hex asm.fa > coding.gff3  # likely coding segments over 40 bits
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
