# Changelog

## 0.10.1 (Verdoornianthus)

- `features`, `orfs`, `hextable` and `hexamer` are in the library too, as
  the modules `mmft::features`, `mmft::orfs` and `mmft::hexamer`, documented
  with tested examples.
  - `features::read` gives the CDS (or other types, `Options::types`) of a
    GenBank/EMBL file, or of a genome with a GFF3/GTF annotation
    (`Options::genome`), as `mmft features` finds them: each a
    `features::Feature` with its name, type, sequence ID, gene name,
    product, pieces (0-based, half-open), location, spliced bases, frame,
    genetic code and `/translation`, and `protein()`, `translate()` and
    `in_frame()`. Features it leaves out come back as `features::Skipped`,
    with the reason. `features::each` hands them out one at a time.
  - `orfs::Finder` finds a sequence's ORFs as `mmft orfs` does
    (`orfs::Options` holds getorf's switches) and returns each as an
    `orfs::Orf`: 0-based, half-open on the forward strand, with its protein
    or nucleotides.
  - `hexamer::Counts` counts training hexamers, `hexamer::Table` makes a
    table from them (`composition`, `ratio`) or reads one (`read`, `parse`),
    and `hexamer::Scanner` returns a sequence's segments as
    `hexamer::Segment`s (0-based, half-open, with strand, frame and bits;
    `Options::best` is `--best`).

  The commands are built on these modules, and their output is unchanged.
  `orfs`, `hextable` and `hexamer` are byte-identical to 0.10.0 on a 100 Mb
  *C. elegans* assembly and 20,000 random sequences, for 65 combinations of
  options. `features` is byte-identical, warnings included, on 1,052
  plastid GenBank entries and *C. elegans* (WBcel235) with NCBI's GFF3 and
  GTF, in 51 runs over options and genome access (one pass, `.fai`, BGZF
  with `.gzi`), and the library gives the command's output in 14 of those
  settings. `translate::Code` is `Clone` and `Debug`.
- `orfs -c -b` gave a start of -1 for a reverse-strand ORF whose last base
  is the sequence's last, reached across the origin (getorf's header gives
  END 0 for it, as `mmft orfs` still does): 0.4-1.3% of the ORFs of short
  random circular sequences. It is now a span past the length, like the
  other ORFs across the origin (`11 20` instead of `-1 8` on a 12 bp
  sequence).

## 0.10.0 (Muriella)

- New commands `hextable` and `hexamer`, a port of Richard Durbin's hexamer
  (MIT; LICENSE-hexamer) with its bugs fixed. `hextable` makes a
  composition-normalised coding hexamer table from coding sequences in frame
  (byte-identical to hextable's), or with `-2 FILE` a log-likelihood table
  against FILE (hextable crashed there); `--code` takes the stops of any NCBI
  code. `hexamer` scores the six frames of each sequence with a table and
  reports every maximal-scoring segment over `-T` bits (default 20) as GFF3:
  found exactly (Ruzzo and Tompa), from the table's values added exactly, with
  N ending segments and coordinates that take in the last codon. hexamer's
  rule misses some segments, and its single-precision running sums go wrong
  along long sequences: on a 592 Mb fish genome a quarter of its segments
  over 20 bits score 20 or less when added exactly, and 61% are off by more
  than a bit. `--classic` writes hexamer's output byte
  for byte instead. Checked against hexamer and an exact reference on 300
  random cases and a 592 Mb genome (`bench/hexamer/`); on that genome it is
  2.2 times faster than hexamer on one thread and 9 times on 4, in a third
  of the memory on one thread. `docs/hexamer.md` is a guide to both: how
  they work, making a good table, choosing `-T`, and an evaluation on
  *C. elegans* chromosome V held out of training (at 20 bits 83% of the
  coding bases and 78% of the exons found; `--classic` 58% and 41%).
  `--best` keeps only the best of overlapping segments (from the highest
  score down, dropping any that shares half of the shorter with one kept):
  on chromosome V at 20 bits it drops 42% of the segments for 1.5 points of
  the coding bases found, and segments on the wrong strand or frame of a CDS
  fall from 21% to 6%.
- The README is shorter; the detail moved to `docs/` (`commands.md`,
  `conventions.md`, `library.md`, `benchmarks.md`).

## 0.9.0 (Pentodon)

- New command `orfs`: open reading frames on both strands, found as EMBOSS
  getorf finds them, stop to stop or (`-s`) start to stop, as proteins,
  nucleotides (`-n`) or BED (`-b`). Lengths are in nucleotides (`-m 30`,
  `-M`); `-T 0` is the standard code with ATG as its only start (getorf's
  default) and any other `-T` an NCBI table with all its start codons; `-c`
  for circular sequences, `-F` for the forward strand only, `--no-met`. The
  output is getorf 6.6.0's byte for byte: 3,200 random cases (294,000 ORFs,
  every mode and table, circular and short sequences) and the 370 Mb
  *Vanessa atalanta* genome in three modes (125,359 and 43,949 ORFs). On that
  genome it is 2.3-2.8 times faster than getorf on one thread and 9-12 times
  on 8, in 68-81 MB (getorf 434 MB). It differs on purpose in a few places.
  An ambiguous codon gives an amino acid, or is a stop, only when every
  reading of it agrees; EMBOSS has some wrong (TRR is a stop though TGG is W,
  YTN is L though TTT is F, MGA is X though both readings are R).
  '-' counts as a position and bases are written as read (U kept), where
  getorf drops gaps and writes U as T. Headers without a description have
  no trailing space. On a circular sequence a frame with no stop codon is
  reported for frame 3 too (getorf tests `>= maxsize` there), and as
  nucleotides with `-n` (getorf writes the protein). The harness is
  `bench/orfs/vs_getorf.py`; with `--iupac` it explains each difference by
  the codons the two translate differently (1,800 cases, none left over).
- A progress line on stderr while input files are read: the share of the
  input read (in bytes as on disk, so compressed bytes for gzip, BGZF and
  zstd), the rate and the time left. On a terminal it is redrawn twice a
  second, but not when the output goes to the same terminal; in a log file
  or pipe it is written every 30 s (`MM_PROGRESS_EVERY=SECONDS`). Nothing is
  shown for runs under 2 s or with `MM_PROGRESS=never`, nor for commands
  that only use an index (`len` and `names` with a `.fai`). With `--verbose`,
  and always in the `--log` file, it ends with `reading done: SIZE in TIME`.
  Every command counts each byte of its input once, whichever way it reads
  it (memory map, streams, BGZF handed to threads, a scan that falls back to
  the plain reader, files opened twice). The cost is at most about 2,000
  calls per GB of input at 7 ns each; against 0.8.0 the timings in
  `bench/progress.sh` (plain, gzip and BGZF, 8 commands) moved by -3.5% to
  +4.9%, within the run-to-run spread.
- Library: `OpenOptions` sets the threads and a progress hook,
  `progress(|n| ...)`, which is passed the new bytes of each file as they are
  read, whichever path reads them (`open`, `open_raw`, `scan`, and the
  `fasta_pieces` and `fastq_map` of a reader it opened). Each byte is passed
  once. `translate::STARTS` has every table's start codons (NCBI's), and
  `Code::aa` translates one codon.
- The docs of `open_with_threads` give the memory of reading compressed
  input: about 6 MiB per thread for BGZF, about 150 MB at 8 threads and
  225 MB at 16 for plain gzip (`bench/mem/`).
- The tests no longer leave `mmft-test-*` directories in `/tmp`: they work
  under cargo's target directory and remove what they make.

## 0.8.0 (Yakushimabryum)

- stderr is now the run log shared by the mm* tools (mm-io's `mmio::log`): a
  start line (command, start time in UTC, threads, inputs and their sizes),
  then reports and warnings, then a summary with wall time, CPU time and peak
  memory (`mmft done in 0.3s · CPU 0.3s (1.0 cores) · peak memory 13.3 MB`),
  or on an error `mmft failed after ...` followed by `mmft: error: ...`.
  New global flags `--quiet` (warnings and errors only: no start line,
  reports or summary), `--verbose` and `--log FILE` (everything with clock times, after
  the provenance record); `MM_LOG=quiet|verbose|debug` sets the level when
  no flag is given. They are long only, so `grep -v` and `trim -q` keep
  their meanings.
- Warnings keep their texts. Reports are now steps, `mmft [0:00:00] dropped
  1 duplicate record(s)` where it was `mmft dedup: dropped 1 duplicate
  record(s)` (`dedup`, `split`, `faidx`, `rename`, `agp -c`), and the notes
  of `features`, `sample` and `rotate` are warnings, `mmft: warning: ...`.
  stdout and every output file are unchanged (56 commands compared with
  0.7.1, byte for byte). The tables of `rotate -t` and `merge -t` are still
  on stderr, between the start line and the summary; `--quiet` leaves them
  alone there with any warnings.
- BGZF output (`-o x.gz`, `Out`, `io::bgzf::ParWriter`) is written by mm-io's
  parallel writer, `mmio::bgzf`, which was mmft's: byte-identical output
  (checked at levels 0 to 12, 1 and 3 threads), 9-25% faster at level 1 on
  FASTQ in mm-io's benchmark, and writing after `finish` is an error rather than a panic.
  `io::bgzf::ParWriter` keeps its signature. `default_threads` is
  `mmio::default_threads`, the same rule.
- New dependency: mm-io 0.2.1 (with its `bgzf` feature), for the library too.
  0.2.1 is required: with 0.2.0, `--log FILE` naming one of the inputs
  replaced that input with the log; now it is an error and the input is left
  alone (test `log_file_never_overwrites_an_input`).
- The minimum Rust version is now 1.88 (was 1.80), as for the other mm*
  crates, so that mmft can use mm-io. The CI job that builds with the
  minimum version checks 1.88.

## 0.7.1 (Wardia)

The `mmft` command is unchanged.

New in the library:

- `mmft::fasta_pieces` reads FASTA on every thread in pieces, as
  `fastq_records` does for FASTQ reads. The input is cut into chunks of
  about 4 MiB at any byte (mapped files, BGZF jobs inflated by the worker
  that reads them, streams), and each worker hands its function the
  `mmft::Piece`s of the records in its chunk: a short record whole, a
  chromosome in a piece per chunk. A record's first piece has its header,
  its last has `last` set, and the pieces' raw bytes, joined, are the
  record's `Record::raw`, whatever the thread count or where the cuts fall.
  `Piece` has `id`, `desc`, `seq_len`, `bases` and `push_bases`. This is
  the public form of what mmkt did with hidden items (`Reader::take_rest`,
  `par::ordered`, `bgzf::par_map`), which are unchanged.

## 0.7.0 (Afrocirsium)

The `mmft` command's output is unchanged. The library has breaking changes,
each one so that a mistake is a compile error rather than a wrong answer,
or so that later additions needn't break anything:

- Every path argument takes anything path-like (`"genome.fa"`, a `&Path`, a
  `PathBuf`), and `-` is stdin (stdout for `Out`). `mmft::scan`,
  `Out::open`, `io::input::open` and `io::input::open_reader` took an
  `Option<&Path>` with `None` for stdin: write `mmft::scan("genome.fa", …)`
  for `mmft::scan(Some("genome.fa".as_ref()), …)`, and `"-"` for `None`.
  The functions that took a `&Path` (`Indexed::open`, `fai::build`,
  `bgzf::scan_blocks`, …) take any path too; callers passing a `&Path` or
  `&PathBuf` need no change.
- `Record::seq` is now `Record::raw`. It is the sequence's bytes as they are
  in the file, line breaks and all, so `rec.seq.len()` read naturally and
  gave the wrong length for multi-line FASTA. Use `rec.seq_len()` for the
  length, `rec.bases()` for the bases, and `rec.raw` where the raw bytes
  are meant. `FqRec::seq`, always one line, keeps its name.
- `Record`, `FqRec`, `RecInfo`, `Format` and `io::flat::Kind` are
  `#[non_exhaustive]`, so fields and formats can be added in a minor
  release. A `match` on `Format` needs a `_` arm.
- The hidden old names `seq::strip_newlines` and `seq::count_newlines` are
  gone: use `seq::strip_non_bases` and `seq::count_non_bases`.

New in the library:

- `io::bgzf::RandomReader::open_unindexed` and `read_virtual(beg, end)` read
  the chunks a tabix or CSI index gives by virtual offset, with no block
  list (`bgzf::virtual_offset` and `split_virtual` do the arithmetic).
  Every chunk of htslib's own `.tbi` files reads back exactly (`tests/tabix.rs`).
- `Indexed::require` opens an indexed FASTA or says why it can't (no
  `.fai`, an older one, plain gzip, zstd, GenBank) and what to do.
- `Indexed::region("chr1:1,001-2,000")` and `Fetcher::fetch_region` take
  regions as samtools writes them, through the same parser as `extract`.
- `id()` and `desc()` on `FqRec` and `RecInfo`, as on `Record`.
- Every `threads` argument takes 0 for `default_threads`, now re-exported
  at the top with `Wrapping`.
- `Out::open_with_level` sets the BGZF compression level.

Fixes:

- FASTQ lines are their bytes less a `\r` ending them on every path. The
  parallel parse (`fastq_records`, `fastq_map`, `scan`, the commands on
  several threads) and the streaming reader dropped every `\r`, so a
  record with `AC\rGT` over `IIII` was read there and refused by
  `Reader::next`, and could reach `fastq_records` with a quality line
  shorter than its sequence. `scan`'s FASTQ lengths now count every byte
  of the sequence line, as the reader does, spaces included.
- gzip from stdin, and plain gzip members inside BGZF files, are decoded
  with zlib-rs's CPU-specific code again (flate2's `runtime_detection`
  feature): `mmft stats - < genome.fa.gz` took 1.13 s instead of 1.55 s on
  a 182 MB file. gzip files opened by name use mmft's own decoder, as
  before.

## 0.6.2 (2026-12-01)

- Spaces and tabs in FASTA sequence lines were counted as bases. They no
  longer are, as in samtools (htslib counts printable characters other than
  space): every command's lengths, statistics and regions skip them, and
  `faidx` writes the `.fai` samtools writes (for 60 bases and a space per
  line, 60 bases per 62-byte line, not 61). The library's `Record::seq_len`,
  `Record::bases`, `Fetcher::fetch` and `mmft::seq` functions skip them too
  (new `seq::is_base`, `count_non_bases` and `strip_non_bases`; the old
  names still work).
- `faidx` refuses a sequence with spaces inside its lines, whose bases a
  `.fai` would misplace (samtools indexes it and then returns the wrong
  bases), and an index fetch that gets fewer bases than asked for is an
  error rather than a short sequence.
- `mask -l` is about 30% faster on one thread, and building a `.fai` 10%.
- A BGZF file with other gzip members in it (a plain `.gz` appended to a
  bgzip file, or a block whose extra field isn't `BC`) was an error ("not a
  BGZF block"); it is read as gzip reads it now, BGZF blocks in parallel and
  the other members in turn. Such a file can't have a `.gzi`, so `faidx`
  says so (before writing anything), and `extract` reads it through.
- Bytes after the end of a BGZF file that aren't gzip are ignored with a
  warning, as gzip does and as mmft already did for plain gzip.
- A BGZF file cut inside a block says so, with the block's byte offset,
  rather than "failed to fill whole buffer"; the same at any thread count
  (one cut inside the first block gave a different error on several threads).
- The "no end-of-file marker" warning was printed twice when an index was
  built in memory (`extract` without a `.fai`, `Indexed::open_or_build`): a
  reader that had read ahead to the end but was dropped early warned too. It
  is printed once, by the reader that reads to the end.

## 0.6.1 (2026-11-29)

- The crate's front page on docs.rs asked for `mmft = { version = "0.5" }`
  in 0.6.0; it says 0.6 now, and a test checks the README and the crate
  docs name the current version.

## 0.6.0 (2026-11-29)

### New commands and options

- `features` reads GFF3 and GTF (recognised from the content) with the
  genome from `-G FASTA` (plain, gzip or BGZF; through its `.fai`/`.gzi`
  when fresh) or a `##FASTA` section: spliced CDS per transcript (the
  default; as `gffread -x`), proteins (`-p`; `gffread -y`), transcripts
  from their exons with `CDS=START-END` (`-t exon`; `gffread -w`), and
  genes or any other type as their span. `-g` matches IDs with or without
  `gene:`/`rna-` prefixes, Name, gene, gene_id and locus_tag; `-l` lists
  the records. On Arabidopsis (Ensembl Plants 63 and NCBI RefSeq), the
  48,321 CDS and proteins and 54,013 transcripts are gffread's, 3x faster
  (0.8 s instead of 2.9 s); on NCBI's annotation 5x (2.0 s instead of
  10.2 s), and mmft also cuts the trans-spliced organelle genes (rps12,
  nad1, nad2, nad5) that gffread gets wrong or stops at.
- `agp`: AGP 2.1 for a scaffolded FASTA, with each sequence an object and the
  stretches between gaps (runs of at least `-g` Ns, default 10 as NCBI's)
  its components, named `ID:START-END` as `contigs` names them;
  `--contigs FILE` writes the components too. `-u` makes runs of exactly 100
  Ns gaps of unknown size (U), and `--gap-type`, `--linkage` and `-e` set the
  gap columns (default `scaffold yes paired-ends`). `-b X.agp` builds the
  objects from the components (through their `.fai` when fresh), and
  `-c X.agp ASM [COMPONENTS]` checks an AGP's syntax and coordinates, that
  its gaps are Ns in ASM and its components aren't, and that the components
  hold the same bases, listing problems by line (exit code 1). On fMasArm1,
  writing takes 0.4 s, building 0.9 s and checking 0.8 s (2.0 s with the
  components); the ToL curation AGP of ilAmpPerf1 hap1 builds its curated
  FASTA byte for byte.
- `trim`: low-quality ends (`-q 20`, or `-q 10,20` for both ends) with
  cutadapt's BWA algorithm, fixed bases from the start and end (`-b`, `-e`),
  then reads shorter than `-m` dropped. On 1.55M HiSeq reads its output is
  cutadapt's, byte for byte, in 0.5 s (cutadapt -j 8: 3.7 s).
- `interleave R1 R2` and `deinterleave -1 R1 -2 R2`: two files of mates to
  one interleaved stream and back, checking that mates' IDs agree (but for
  `/1`, `/2`) and their counts match. `interleave` writes what `seqtk
  mergepe` does, in 1.9 s instead of 10.7 s.
- `--pairs` for `seq`, `grep`, `head`, `sample` and `trim` reads interleaved
  mates two at a time: `seq` and `trim` keep a pair only if both mates pass,
  `grep` if either matches, `head -n` and `sample` count pairs. Reads still
  run in parallel chunks. Paired trimming (`interleave | trim --pairs -q 20
  -m 50 | deinterleave`) matches `cutadapt -q 20 -m 50 -o -p` in 2.1 s
  instead of 5.6 s.
- `seq -Q Q` keeps reads whose mean quality (the Phred score of their mean
  error probability, as seqkit `seq -Q`) is at least Q.
- `stats` on FASTQ appends the share of bases at Q20 and Q30 or better and
  the mean quality (`q20_pct`, `q30_pct`, `mean_qual`; NA for FASTA), the
  same numbers as `seqkit stats -a`. On 2M reads they cost `stats` 0.02 s
  on 8 threads (0.16 s instead of 0.14 s; seqkit on 1.55M reads takes 2.6
  s) and 0.34 s on one.

### Input

- Plain (non-BGZF) gzip files are decompressed on several threads, as
  rapidgzip does: each thread guesses where a deflate block starts in its
  part of the file and decodes it with the 32 KiB before it unknown, and
  the guesses are checked in order, so the output is always what gzip gives
  (each member's CRC and length are checked too). `stats` on a 600 Mb genome
  as plain gzip takes 0.37 s on 8 threads instead of 1.8 s, and on ENA's
  `.fastq.gz` of 1.18M E. coli reads 0.37 s instead of 1.5 s, using 190 and
  300 MB of memory (30 and 70 MB on one thread). On one thread it is still
  10-25% faster than before (mmft's own decoder instead of zlib-rs); gzip
  from stdin is still read with zlib-rs on one thread.
- zstd input (`.zst`, one or more frames, `zstd --long` included), detected
  from the bytes like gzip: a 600 Mb genome reads in 1.2 s, libzstd's own
  speed. It can't be indexed, like plain gzip. The library reads it with
  the `zstd` feature, on by default; `io::input::Compression` gains `Zstd`
  and is now `#[non_exhaustive]`.
- Bytes after the last gzip member that aren't another member (a list of
  file names appended to a `cat` of `.gz` files, say) are ignored with a
  warning, as gzip does, instead of failing the whole file; zero padding is
  ignored silently. Something that starts like a member must still be one.

### The library

- The library: `mmft::qual` (Q20/Q30 counts, mean quality, quality
  trimming), and `Want::qual`, which gives the parallel scan's FASTQ
  records their quality summary (`RecInfo::qual`).
- Breaking for library users: `Want` and `RecInfo` gain a `qual` field
  (build a `Want` with `..Default::default()`), and
  `io::input::Compression` is `#[non_exhaustive]`, with a new `Zstd`.
  `Indexed::open_or_build` reads regions through an index built in memory
  when there is no `.fai` (as `agp -b` now does).

## 0.5.1 (2026-11-29)

- `locate -c` names the file in a first column when given several files,
  as `len` and `gc` do, so equal IDs in different files can be told apart;
  `-H` adds it for one file. BED output is unchanged.
- Reading BGZF in order (record commands such as `seq` and `grep`, and the
  library's `Reader`) keeps at most two 2 MiB jobs per thread in flight and
  uses at most 8 inflate threads, which is all one reader can take: `seq`
  on a 600 Mb `.fa.gz` with `-j 32` peaks at 77 MB instead of 333 MB, as
  fast as before. Scans (`stats`, `len`, ...) are unchanged.
- The library: `mmft::open_with_threads(path, n)` sets how many threads
  inflate BGZF (`mmft::open` uses the default count).

## 0.5.0 (2026-11-29)

### New commands and options

- `windows` (alias `sliding`): windows of `-W` bases every `-s` bases along each
  sequence, as FASTA/FASTQ named `ID:START-END` or as BED (`--bed`, from the
  `.fai` when there is one). The last window ends at the sequence end; `-F`
  keeps only full-size windows, and `-c` runs windows across the origin of
  circular sequences.
- `extract` and `faidx`: `--mark-strand rc|no|sign` chooses how headers mark
  reverse-complemented pieces: `/rc` (the default, as before), nothing, or
  `(+)`/`(-)` on every piece, as `bedtools getfasta -s`.
- `dust`: low-complexity regions by symmetric DUST (sdust's algorithm, window
  64, threshold 20), as BED or as soft- (`-m`) or hard-masked (`--hard`)
  sequences. On A/C/G/T the intervals are sdust's and dustmasker's; a base
  other than A/C/G/T ends a stretch (sdust carries its window across gaps). Big
  sequences are split over all threads.
- `mask`: masks BED regions or the soft-masked bases (`--lower`), soft
  (lowercase) or hard (`--hard`, `--char C`), or everything else (`-v`),
  keeping the line layout; FASTQ keeps its qualities.
- `contigs` (aliases `cutn`, `cutN`): splits sequences at runs of `-g` Ns
  (default 1, as `stats` counts contigs) into pieces named `ID:START-END`, or
  lists them as BED (`--bed`); `-m` drops short ones. The same output as
  `seqtk cutN -n G -p <large>`.
- `rename -e REGEX -r STR`: replaces every match in each header first (`$1`,
  `${name}` for groups, `{nr}` for the record number).

### The library

- The library: `mmft::open`, `Reader` (any `Read`; `Record::bases` lends
  the clean sequence where it can), `fastq_map` (a function on every read,
  in parallel, results in order) and its full form `fastq_records`, `scan`,
  `Indexed`, `Out`, BGZF, GenBank/EMBL features, `Dust` and the sequence
  kernels (with `seq::motif_classes` for IUPAC motifs), every item
  documented, with 32 tested examples. Malformed input is a `ParseError`
  (kind and byte offset) inside the `anyhow::Error`, the same from the
  sequential and the parallel readers. The command's own plumbing is hidden from the docs
  and carries no stability promise. The command's dependencies (clap,
  regex, xxhash) are behind the default `cli` feature, so
  `default-features = false` gives the library alone.

### Speed

- FASTQ reports (`len`, `num`, `stats`, `gc`, `comp`, `gaps`) read the input in
  parallel chunks like FASTA: 3-5x faster on plain and BGZF FASTQ. `seq`
  (and `reverse`, `wrap`, `flatten`) and `grep`/`filter`/`regex` read FASTQ in
  parallel chunks too: 4-5x faster on plain FASTQ, about 2x on BGZF. Outputs are
  unchanged.
- `sample` and `dedup` run in parallel: FASTQ in chunks, plain FASTA a
  memory-mapped chunk per worker. The output is unchanged (the same records
  for the same `--seed`). On 1.18M E. coli reads (8 threads), `dedup -b`
  takes 0.36 s instead of 1.08 s and `sample -n 1000` 0.08 s instead of
  0.22 s; `dedup` on Swiss-Prot 0.24 s instead of 0.45 s.
- `dedup -n` tells IDs apart by a 128-bit hash, as sequences already were:
  16 bytes per distinct record instead of the ID itself, and 3.5x faster.
- FASTA scans (`num`, `len`, `gc`, `stats`, ...) of many short records
  allocate nothing per record: `num` on Swiss-Prot takes 0.11 s instead of
  0.16 s.
- FASTQ record commands on a BGZF file inflate and parse each block in the
  same worker: `seq -a` on 8M BGZF reads takes 0.59 s instead of 1.08 s.
  With `-j 1`, scans of BGZF inflate on a helper thread: `stats -j 1` 3.4 s
  instead of 6.2 s.
- `gc`, `comp` and other tables print decimals without Rust's formatting
  machinery (same digits): `comp` on 8M reads takes 3.1 s instead of 10.7 s.

### Changes

- A command that fails partway (a malformed record, say) now writes all the
  output it produced before stopping: the last 1 MiB or so used to be lost,
  and a `-o out.gz` file was often left empty. A BGZF file written that way
  has no end-of-file marker, so htslib reports it as possibly truncated;
  the exit code is still 1. In the library, an `Out` or `bgzf::ParWriter`
  dropped without `finish` writes its buffer the same way.
- FASTQ errors are worded the same and give the same offset (the record's)
  whichever reader finds them; a FASTQ that ends inside its sequence line
  is reported as truncated, not as "only 4-line FASTQ is supported".
- `stats` on protein FASTA (its first 64 kb of sequence mostly letters
  other than A, C, G, T, N) reports no gaps: an N there is asparagine, not
  a gap, so contigs are the records. Swiss-Prot took 0.64 s; now 0.10 s.

## 0.4.0 (2026-11-28)

A rewrite with its own FASTA/FASTQ parser and I/O; noodles is no longer used.

### Input and output

- Reads plain, gzip and BGZF input, detected from the bytes rather than the file
  name; BGZF is decompressed on several threads (libdeflate). Output named `.gz`
  or `.bgz` is written as BGZF, so it can be indexed.
- Reads 4-line FASTQ; record commands write FASTQ back out (`seq -a` writes FASTA).
- Reads GenBank and EMBL files as FASTA (`>ACCESSION.VERSION DEFINITION`).
- Uses fresh `.fai`/`.gzi` indexes: `len`, `names`, `num` and `n50` read only the
  index, and `extract` reads only the bytes it needs, also inside a `.fa.gz`.
- Uses every thread: reports scan chunks of the input in parallel, transforms
  spread single records over all cores, and `faidx` builds indexes in parallel.
  `-j` defaults to `$LSB_DJOB_NUMPROC` in an LSF job, else up to 8.

### New commands

- `stats` (N50/L50, auN, N90, contig N50 split at N runs, gaps, GC%, soft-masked %),
  `comp`, `gaps`, `locate`, `telomere`, `skew`.
- `faidx` (samtools-compatible `.fai`, plus `.gzi` for BGZF), `grep`, `seq`, `head`,
  `sort`, `dedup`, `split`, `rename`, `wrap`, `flatten`.
- `features`: sequences or proteins of GenBank/EMBL features, or a feature table.
- `rotate`: start circular sequences at a position, a motif or per-sequence starts.

### New options

- `extract`: BED input (strand-aware), region files, `-r` from every record,
  `--rc`, `-f` flanks, `-e` the first and last N bases of each sequence, and `-c`
  for regions across the origin of circular sequences.
- `locate --circular` finds motif hits across the origin.
- `translate`: any frames and every NCBI genetic code.

### Breaking changes

- `len` prints `ID, length`, adding a file column only for several files or `-H`;
  `-e`/`-l` have moved to `seq -m/-M`.
- `gc` prints `ID, GC fraction` over A+C+G+T; `stats` GC% is over A+C+G+T.
- File labels are paths as given, not basenames.
- `extract` headers are `ID:START-END`. `filter` no longer edits descriptions.
  `trans` is now `translate -f 6`, with `_frame=N` added to IDs.
- `sample -s` counts bases, and sampling is seeded (`--seed`, default 11).
- `reverse` complements IUPAC codes, and `telomere` matches soft-masked repeats.
- Sequence output keeps the input's line width.

### Fixes

- `min` could panic on empty sequences.
- A lone `\r` inside a sequence was left out of lengths but kept in the output.
- `split` named `.fasta` inputs wrongly.
- `trans` lost frame labels on records without descriptions.
- Errors on stdin were treated as the end of input.

Earlier versions: see the GitHub releases.
