# Changelog

## Unreleased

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
- FASTQ reports (`len`, `num`, `stats`, `gc`, `comp`, `gaps`) read the input in
  parallel chunks like FASTA: 3-5x faster on plain and BGZF FASTQ. `seq`
  (and `reverse`, `wrap`, `flatten`) and `grep`/`filter`/`regex` read FASTQ in
  parallel chunks too: 4-5x faster on plain FASTQ, about 2x on BGZF. Outputs are
  unchanged.
- `contigs` (aliases `cutn`, `cutN`): splits sequences at runs of `-g` Ns
  (default 1, as `stats` counts contigs) into pieces named `ID:START-END`, or
  lists them as BED (`--bed`); `-m` drops short ones. The same output as
  `seqtk cutN -n G -p <large>`.
- `rename -e REGEX -r STR`: replaces every match in each header first (`$1`,
  `${name}` for groups, `{nr}` for the record number).
- `gc`, `comp` and other tables print decimals without Rust's formatting
  machinery (same digits): `comp` on 8M reads takes 3.1 s instead of 10.7 s.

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
