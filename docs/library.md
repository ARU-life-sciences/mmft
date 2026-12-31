# Library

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
the sequence kernels; `features::read` gives the CDS (or other features) of a
GenBank/EMBL file, or of a genome with a GFF3/GTF annotation, spliced, as
`mmft features` does; `orfs::Finder` finds open reading frames as `mmft orfs`
(EMBOSS getorf) does, and `hexamer::Table` and `hexamer::Scanner` make
hexamer tables and find likely coding segments as `mmft hextable` and
`mmft hexamer` do. Malformed input is a `ParseError` (what and where)
inside the `anyhow::Error`. Paths can be given as strings, `&Path` or
`PathBuf`, with `-` for stdin; every `threads` argument takes 0 for the default.
The library needs none of the command's dependencies (add
`features = ["zstd"]` to read zstd):

```toml
[dependencies]
mmft = { version = "0.10", default-features = false }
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

ORFs and coding segments take one sequence at a time and give 0-based,
half-open coordinates on the forward strand; a `Finder` or `Scanner` can be
shared by threads. Here, ATG-to-stop ORFs of at least 100 codons in the
bacterial and plastid code, and segments over 20 bits with a table from
`mmft hextable`:

```rust
use mmft::hexamer::{self, Scanner, Table};
use mmft::orfs::{self, Finder};

let finder = Finder::new(orfs::Options { start: true, min_len: 300, table: 11, ..Default::default() })?;
let scanner = Scanner::new(Table::read("species.hex")?, hexamer::Options::default())?;
let mut r = mmft::open("plastid.fa")?;
while let Some(rec) = r.next()? {
    let bases = rec.bases();
    for orf in finder.find(&bases) {
        println!("orf\t{}\t{}\t{}", orf.start, orf.end, String::from_utf8_lossy(&orf.seq));
    }
    for s in scanner.segments(&bases) {
        println!("segment\t{}\t{}\t{}\t{:.1}", s.start, s.end, if s.reverse { '-' } else { '+' }, s.bits);
    }
}
```

Features come a file at a time. Here, each CDS of a GenBank file with its
protein (the `/translation` qualifier, else the bases translated in the
feature's `/transl_table`); for GFF3 or GTF, set `genome` as well:

```rust
use mmft::features::{self, Options};

let found = features::read("plastid.gb", &Options::default())?;
for f in &found.features {
    println!("{}\t{}\t{}", f.id, f.location, String::from_utf8_lossy(&f.protein()?));
}
for s in &found.skipped {
    eprintln!("skipped {s}");
}
```

The crate documentation (`cargo doc --open --no-default-features`) has an
example for each.
