# Peak memory when reading gzip and BGZF (2026-12-16)

The measurements behind `reports/readers-2026-12.typ`: mmft's readers alone, and mdax built on
needletail and on mmft, on the nrCaeEleg92 HiFi reads (BGZF) and the celegans_wga ONT reads
(plain-gzip FASTQ).

- `readmem.rs` reads a file through `mmft::open_with_threads` and sums GC, optionally handing
  batches of 1000 copied reads to worker threads (`readmem FILE THREADS [WORKERS]`). A sampler
  thread records peak `RssAnon`/`RssFile` from `/proc/self/status`. It is kept here rather than in
  `examples/` so it isn't built with the crate; to run it, copy it to `examples/` and
  `cargo build --release --example readmem`.
- `run1.sh` (LSF 668123, 8 cores) and `run2.sh` (LSF 669923, 16 cores) time each run with
  `/usr/bin/time` and sample `/proc/PID/status` every 0.2 s. Submit with
  `bq -n 16 -m 24G -t 4h -J mmft_mem -- $PWD/run2.sh`. They expect their binaries in `$W/bin`
  (readmem; mdax v0.2.0 = needletail; mdax d1bdb3f = mmft 0.6.2, byte-identical to the sweep's
  `mmft_swap/bin/{ref,final2}/mdax`; d1bdb3f with `chan_cap = 32` in `src/main.rs`). That
  scratch dir has been deleted, so set `W` and rebuild them to rerun.
- `results1.tsv`, `results2.tsv`: the tables. `maxrss_MB` and `peak_*_MB` are MiB.
