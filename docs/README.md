# mmft docs

The detail behind the [README](../README.md):

- [commands.md](commands.md): every command and its main options, the options all commands share,
  the run log on stderr, examples, and statistics in windows.
- [conventions.md](conventions.md): IDs, coordinates, line widths, indexes, FASTQ, GenBank/EMBL,
  GFF3/GTF, circular coordinates, strand marks, DUST, AGP, qualities, pairs and gzip members.
- [hexamer.md](hexamer.md): finding coding sequence with `hextable` and `hexamer`: how the tables
  and segments work, training data, choosing a threshold, an evaluation on *C. elegans*, and the
  differences from Durbin's hexamer.
- [library.md](library.md): the Rust library's readers and writers, and a comparison with needletail.
- [benchmarks.md](benchmarks.md): speed against seqkit, samtools, seqtk and FasterFASTA, on
  genomes and reads, and where the speed comes from.

`mmft COMMAND -h` has each command's full options, and [docs.rs/mmft](https://docs.rs/mmft) the
library's API.
