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
the sequence kernels. Malformed input is a `ParseError` (what and where)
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

The crate documentation (`cargo doc --open --no-default-features`) has an
example for each.
