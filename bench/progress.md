# What the progress line costs

The question was whether the progress hook slows reading down: does the
build with the hook (unreleased, after 0.8.0) read more slowly than 0.8.0?
Both builds were made from source with the same toolchain into the same
target directory.

`progress.sh DIR` times both builds on the same node, in alternating order,
with a warm-up run first. There are 7 runs of each command, and it reports
median wall times. The inputs are the *Vanessa atalanta* genome flattened
and repeated 8 times (g8.fa, 3.0 GB), the same file as gzip -1 (1.1 GB), and
a 2.5 GB BGZF HiFi FASTA. It ran on 8 cores as an LSF job (716025,
2026-12-16):

| case | 0.8.0 (s) | with hook (s) | change |
|---|---:|---:|---:|
| plain, stats | 1.14 | 1.10 | -3.5% |
| plain, seq | 2.50 | 2.47 | -1.2% |
| plain, dedup | 1.25 | 1.25 | 0.0% |
| plain, translate | 0.41 | 0.43 | +4.9% |
| BGZF, stats | 3.32 | 3.44 | +3.6% |
| BGZF, seq | 4.18 | 4.30 | +2.9% |
| gzip, stats | 4.15 | 4.28 | +3.1% |
| gzip, seq | 4.34 | 4.28 | -1.4% |

The changes are within the spread between runs. An earlier job had plain
stats at +5%; no case's 7 runs separate (the clearest, BGZF stats, has a
Mann-Whitney U of 33.5 of 49), and four cases came out slower, three faster
and one unchanged. Wall time on a shared node cannot resolve 1%.

So the hook's cost was counted directly instead. A small program read the
same files through `OpenOptions` with a counting hook (`next` and `scan`, 8
threads):

| input | hook calls | per GB |
|---|---:|---:|
| plain FASTA, 2.96 GB | 257 (next), 707 (scan) | 87, 239 |
| gzip -1, 1.08 GB | 2,055 | 1,908 |
| BGZF HiFi FASTA, 2.48 GB | 2,362 | 954 |
| gzip FASTQ, 178 MB | 339 | 1,908 |

Each call costs about 7 ns: a `fetch_max` on the high-water mark, an
indirect call and mm-io's one relaxed atomic add. That makes at most about
17 µs per run, around 0.0005% of these timings. In every case the bytes
passed to the hook summed to exactly the file's size.
