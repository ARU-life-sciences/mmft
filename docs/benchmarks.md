# Benchmarks

The genomes below are public Tree of Life assemblies: fMasArm1 is *Mastacembelus armatus*
GCA_900324485.3 (592 Mb, 123 sequences), dmAdoAnnu1 is *Adonis annua* hap1 GCA_964200825.2
(14.1 Gb, 7,367 sequences, 4.5 GB as BGZF). The ORF benchmark is in
[`bench/orfs/`](../bench/orfs/README.md), on *Vanessa atalanta* (370 Mb).

In brief, with the input page-cached on an 8-thread share of a compute node:

| compared with | task | mmft is |
|---|---|---:|
| seqkit 2.10 | reports on a 600 Mb genome (lengths, stats) | 24-100x faster |
| samtools 1.21 | building `.fai` / `.gzi` | 15-30x faster |
| seqtk 1.4 | reports / transforms on the same genome | 16-100x / 3-12x faster |
| FasterFASTA | 22 FASTA and FASTQ tasks (stats, FASTQ to FASTA, reverse complement, dedup, sample) | faster on all 22: 1.2-20x, typically 2x |
| needletail 0.6 | reading records from Rust ([library.md](library.md)) | 1.1-3x on one thread, 6-34x on eight |

FasterFASTA was run on 1.18M E. coli reads (plain, gzip and BGZF), 8M
150 bp reads, the genome and Swiss-Prot, and gave the same output as mmft.
With one thread each mmft was faster on all 22 tasks too (1.5-17x), and
`dedup` used 114-168 MB of memory where FasterFASTA used 0.7-1.1 GB. The
details:

600 Mb fish genome (`fMasArm1`, 123 sequences, 80-column lines), page-cached,
on an 8-thread share of a shared compute node, compared with mmft 0.3.2, seqkit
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

On a 14 Gb genome stored as a 4.5 GB BGZF release on a parallel file system (`dmAdoAnnu1`),
`mmft -j 8 stats` takes 4.9 s using 118 MB of memory. With its index,
`mmft len` takes 0.05 s and extracting 1 Mb from the middle takes 0.1 s.

On 8 million 150 bp reads (a 2.6 GB FASTQ), `stats` takes 0.8 s (4.1 s in
0.4.0), `comp` 3.1 s (10.7 s), `dust` 7.9 s (`sdust`: 139 s), FASTQ to FASTA
0.32 s (1.8 s) and `grep -f` with 200,000 IDs 1.5 s (5.4 s).

## Where the speed comes from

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

## Plain gzip on several threads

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
