# mmft

mmft (my minimal FASTA toolkit) is a command-line tool and Rust library for FASTA, FASTQ and
GenBank/EMBL files, plain, gzip, BGZF or zstd. It reports lengths and assembly statistics, extracts
regions, and selects and transforms records, and writes TSV, BED, FASTA or FASTQ. It does the
everyday work of seqkit, seqtk and `samtools faidx`, and is 15 to 100 times faster than seqkit and
samtools at the reports and indexes below.

## Install

```sh
cargo install mmft          # or a binary: https://github.com/ARU-life-sciences/mmft/releases
conda install -c bioconda mmft
```

Binaries are for Linux x86_64, macOS (Apple silicon and Intel) and Windows x86_64. Building needs
Rust 1.88 or later and a C compiler (for libdeflate and zstd).

## Usage

```sh
mmft stats asm.fa.gz                          # contiguity, gaps, GC, masking
mmft len asm.fa.gz | sort -k2,2nr | head -5   # five longest sequences
mmft faidx asm.fa.gz                          # .fai (+ .gzi for BGZF), as samtools faidx
mmft extract asm.fa.gz chr1:1-1000 chrM       # regions, fast with .fai/.gzi
mmft grep -f ids.txt -v reads.fq.gz           # drop listed reads (FASTQ stays FASTQ)
mmft seq -m 1000 -i -w 0 asm.fa               # >= 1 kb, bare IDs, one line each
mmft trim -q 20 -m 50 reads.fq.gz > trim.fq   # 3' ends below Q20 off, then >= 50 bases (cutadapt -q)
```

The format is found from the bytes, not the file name, and `-` is stdin. Every command takes `-j N`
threads (default: an LSF job's slots, else up to 8), `-o FILE` (a `.gz` name writes BGZF, which
can be indexed) and `--no-index`. `mmft COMMAND -h` has the rest.

| Command | What it does |
|---|---|
| `len`, `names`, `num`, `n50` | lengths, IDs, record count and total bases, N50 |
| `stats` | per file: N50, auN, contig N50, gaps, GC%, soft-masked %; read qualities |
| `gc`, `comp` | GC fraction, or base composition, per record |
| `gaps`, `locate`, `dust` | N runs, motif hits (IUPAC, both strands) and low-complexity regions, as BED |
| `telomere`, `skew` | telomeric repeats at each end; GC skew in windows |
| `extract`, `faidx` | regions by name, `NAME:START-END` or BED; samtools-compatible `.fai` and `.gzi` |
| `windows`, `contigs` | fixed-size windows; contigs between N runs (seqtk cutN) |
| `agp` | write, build (`-b`) or check (`-c`) AGP 2.1 |
| `mask` | soft- or hard-mask BED regions, or the soft-masked bases |
| `grep`, `filter`, `regex` | records by ID list or header regex |
| `seq`, `wrap`, `flatten`, `reverse` | rewrap, filter by length or quality, FASTQ to FASTA; reverse complement |
| `translate`, `orfs` | translation in any frames and NCBI codes; open reading frames (EMBOSS getorf) |
| `hextable`, `hexamer` | likely coding segments, from hexamer tables ([guide](docs/hexamer.md)) |
| `head`, `sample`, `sort`, `dedup` | first N; a seeded sample; by length or name; drop duplicates |
| `rename`, `merge`, `split` | new IDs; all records into one; one file into many |
| `trim`, `interleave`, `deinterleave` | quality-trim reads (cutadapt `-q`); two files of mates into one and back |
| `rotate`, `min` | a new start for circular sequences; their minimal rotation |
| `features` | GenBank/EMBL, or GFF3/GTF with a genome (as gffread): sequences, proteins or a table |

[docs/commands.md](docs/commands.md) has more on each command, and more examples.

### Library

The library needs none of the command's dependencies (add `features = ["zstd"]` to read zstd):

```toml
[dependencies]
mmft = { version = "0.10", default-features = false }
```

```rust
fn main() -> Result<(), Box<dyn std::error::Error>> {
    // records in order: FASTA, FASTQ or GenBank, plain or compressed
    let mut r = mmft::open("reads.fq.gz")?;
    while let Some(rec) = r.next()? {
        let gc = rec.bases().iter().filter(|&&b| b == b'G' || b == b'C').count();
        println!("{}\t{}\t{gc}", String::from_utf8_lossy(rec.id()), rec.seq_len());
    }
    // one region through genome.fa.gz.fai (and .gzi)
    let idx = mmft::Indexed::require("genome.fa.gz")?;
    let mut bases = Vec::new();
    idx.fetcher()?.fetch_region(&idx, "chr1:1,001-2,000", &mut bases)?;
    Ok(())
}
```

`fastq_map`, `fasta_pieces` and `scan` read on every thread. Reading is 1.1 to 3 times faster than
needletail 0.6 on one thread, 6 to 34 on eight ([docs/library.md](docs/library.md)). API docs:
[docs.rs/mmft](https://docs.rs/mmft).

## Output

Tables are tab-separated, on stdout. Regions, and the record names they give (`chr1:1001-2000`),
are 1-based and inclusive. BED is 0-based and half-open. `len`, `names`, `gc`, `comp` and
`locate -c` gain a leading file column for several files, or with `-H`.

| Command | Columns |
|---|---|
| `len`, `gc` | ID, length; ID, GC fraction over A+C+G+T |
| `stats` | header line; file, n_seqs, total_bp, gc_pct, n_pct, min_len, max_len, n50, l50, auN, n90, l90, n_contigs, contig_n50, contig_l50, n_gaps, masked_pct, q20_pct, q30_pct, mean_qual (NA for FASTA) |
| `comp` | header line; id, length, A, C, G, T, N, other, gc_pct, masked_pct |
| `gaps` | BED: ID, start, end, length |
| `locate` | BED6: ID, start, end, pattern, `.`, strand; with `-c`, ID, pattern, hits |

`telomere`, `skew` and `features -l` also start with a header line. Record commands write FASTQ
for FASTQ input (`seq -a` writes FASTA) and keep the input's line width unless `-w` is given.

stderr is the run log (mm-io's): a start line, steps and warnings, then wall time, CPU time and
peak memory. `--quiet` keeps only warnings and errors, and `--log FILE` keeps everything. An error
ends with `mmft: error: ...` and exit status 1.

```
$ mmft gaps asm.fa
mmft 0.10.0 gaps · started 2026-12-17 18:29:54 UTC · 8 threads · asm.fa (65 B)
chr1	8	18	10
mmft done in 0.0s · CPU 0.0s · peak memory 5.8 MB
```

## Performance

| Task | Data | mmft | Reference |
|---|---|---|---|
| lengths | fMasArm1, plain FASTA | 0.03 s | 0.72 s (seqkit 2.10 `fx2tab -nl`) |
| assembly stats | fMasArm1, plain FASTA | 0.04 s | 4.1 s (seqkit `stats -a`) |
| assembly stats | fMasArm1, BGZF | 0.14 s | 8.9 s (seqkit `stats -a -j 4`) |
| build `.fai` + `.gzi` | fMasArm1, BGZF | 0.17 s | 2.5 s (samtools 1.21 `faidx`) |
| 8,720 regions | fMasArm1, BGZF | 0.43 s | 0.66 s (samtools `faidx -r`) |
| low-complexity regions | fMasArm1 | 5.5 s | 95 s (sdust), 126 s (dustmasker) |
| ORFs, start to stop | *Vanessa atalanta*, 370 Mb | 2.4 s; 8.4 s on 1 thread | 23.7 s (EMBOSS getorf 6.6.0) |
| assembly stats | *Adonis annua*, 14 Gb, 4.5 GB BGZF | 4.9 s, 118 MB | |

Wall times on 8 threads; fMasArm1 (*Mastacembelus armatus* GCA_900324485.3, 592 Mb) was
page-cached. *Adonis annua* is GCA_964200825.2. [docs/benchmarks.md](docs/benchmarks.md) has more
cases (FASTQ, plain gzip, seqtk); [`bench/orfs/`](bench/orfs/README.md) has the ORF scripts.

**Correctness.** `orfs` writes getorf 6.6.0's output byte for byte on 3,200 random cases and on the
*Vanessa atalanta* genome. `trim` writes cutadapt's on 1.55M HiSeq reads. `features -G` gives
gffread's CDS, proteins and transcripts on two *Arabidopsis* annotations, except where gffread
fails. `dust` finds sdust's intervals on A/C/G/T.

## Limitations

- gzip from stdin and zstd are read on one thread. Plain gzip files are read on several, using
  more memory (190 MB for a 600 Mb genome on 8 threads).
- FASTQ must have 4 lines per record, with Phred+33 qualities.
- Plain gzip, zstd, GenBank/EMBL and FASTQ can't be indexed; `mmft seq -o asm.fa.gz` rewrites a
  FASTA as BGZF.
- GC% is over A+C+G+T; seqkit divides by the full length.
- `windows` leaves out windows inside a sequence's last window; seqkit sliding -g keeps them.
- `dust` stops at any base other than A/C/G/T, where sdust's window runs on.
- `orfs` differs from getorf on ambiguous codons, `-` and U, on purpose
  ([bench/orfs/README.md](bench/orfs/README.md)).
- `sort` holds every record in memory; `sample -s` and `split -p` need a file, not stdin.

## More

- **Indexes.** A `.fai` (and `.gzi` for BGZF) is used only if it is at least as new as the FASTA.
  `len`, `names`, `num` and `n50` then read only the index, and `extract` only the bytes it needs.
- **Circular sequences**: `extract -c`, `locate --circular` and `windows -c` cross the origin.
- **Statistics in windows.** `mmft windows -W 10k asm.fa.gz | mmft comp` gives a row per window,
  matching [fasta_windows](https://github.com/tolkit/fasta_windows) on a 609 Mb assembly.
- **Read pairs.** `--pairs` (`seq`, `grep`, `head`, `sample`, `trim`) keeps interleaved mates together.
- [docs/conventions.md](docs/conventions.md): IDs, line widths, formats, AGP, DUST and pairs, in full.

## Citation and related tools

There is no paper: cite the repository and the version used.

- [seqkit](https://github.com/shenwei356/seqkit), [seqtk](https://github.com/lh3/seqtk) and
  [samtools](https://www.htslib.org): mmft does their everyday jobs; its `.fai` is samtools'.
- [gffread](https://github.com/gpertea/gffread), [cutadapt](https://github.com/marcelm/cutadapt)
  and [EMBOSS](https://emboss.sourceforge.net) getorf: `features -G`, `trim` and `orfs` match them.
- [hexamer](https://github.com/richarddurbin/hexamer): `hextable` and `hexamer` port it.
- [sdust](https://github.com/lh3/sdust): `dust` ports it. Symmetric DUST: Morgulis et al. (2006),
  *J Comput Biol* 13:1028, [doi:10.1089/cmb.2006.13.1028](https://doi.org/10.1089/cmb.2006.13.1028).
- [rapidgzip](https://github.com/mxmlnkn/rapidgzip): how plain gzip is decoded on several threads.
- [needletail](https://github.com/onecodex/needletail): the Rust reader the library is compared with.
- [mm-io](https://github.com/ARU-life-sciences/mmio): the run log and the BGZF writer.

## Licence

MIT ([LICENSE](LICENSE)). `dust` ports sdust from minimap2's `sdust.c` (MIT; Copyright (c) 2018-
Dana-Farber Cancer Institute, 2017-2018 Broad Institute, Inc.). `hextable` and `hexamer`
port Richard Durbin's hexamer (MIT; [LICENSE-hexamer](LICENSE-hexamer)).
