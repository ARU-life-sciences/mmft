#import "@local/report:0.1.0": *
#show: report.with(
  title: "mmft readers: memory, a progress hook, and new commands",
  subtitle: "Three questions from the to-do list, looked into on 2026-12-16 (mmft 0.8.0)",
  abstract: [
    The extra 0.3 to 1 GB that mdax showed after moving from needletail to mmft is mdax's own
    reader queue filling up because mmft reads faster, not mmft's buffers: with that queue cut
    from 512 batches to 32, mdax runs at the same speed with 0.5 GB less. mmft's own readers
    hold 10 to 240 MB, about half of which glibc keeps after the threads free it. A progress hook
    is straightforward: every way mmft reads a file already knows how many compressed bytes it
    has used, in steps of at most 16 MiB. Of the candidate commands only `orfs` has
    demand that nothing on the farm meets.
  ],
  toc: false,
)

= Memory when reading gzip and BGZF

mdax's sweep (December 2026) reported peak RSS rising from 527 to 1,502 MB on HiFi reads, and
from 1,004 to 1,315 MB and 824 to 1,539 MB on two ONT read sets (means of two runs; MB here and
in the tables are MiB), when it switched from needletail to mmft 0.6.2. mmft's gzip and
BGZF readers have not changed since 0.6.2, so the measurements below use mmft 0.8.0 for the
reader alone and the sweep's own frozen mdax binaries, which are byte-identical to the ones I
ran. Each run was timed with `/usr/bin/time`; anonymous and file-backed memory were sampled
from `/proc` every 0.2 s. The scripts are `bench/mem/run1.sh` and `run2.sh`; the reader alone
is `bench/mem/readmem.rs`, which reads through `mmft::open_with_threads` and optionally hands
batches of 1000 copied reads to worker threads, much as mdax does.

== mdax: its own queue

#figure(
  tsv-table(read("../bench/mem/results2.tsv"), cols: ("run", "wall_s", "maxrss_MB", "peak_anon_MB")),
  caption: [LSF job 669923, node-14-10, 16 cores. `m_` rows are mdax on the sweep's HiFi file
  (`nrCaeEleg92_raw.fasta.gz`, BGZF, 1.39 M reads, 10.3 Gb) with `--mode balanced`: `ref` is
  the needletail build, `new` the mmft build, `cap32` the mmft build with only its reader queue
  cut to 32 batches, `T` glibc's mmap threshold fixed (`MALLOC_MMAP_THRESHOLD_=131072`), and
  `a`/`b` repeats. `r_` rows are the reader alone: `raw` that file, `ont` the 7.0 GB plain-gzip
  ONT FASTQ `celegans_wga.fastq.gz`; `tN` decode threads, `wN` worker threads.],
) <tab-mdax>

mdax's reader thread fills a queue of up to 512 batches of 256 reads (`chan_cap` in
`src/main.rs`, `BATCH_SIZE` in `src/pipeline.rs`): 131,072 reads, about 0.97 GB at the HiFi
file's mean read length of 7.4 kb. The queue fills only when reading outpaces the workers.
With 16 workers, needletail's single decoding thread did not keep up with them, so mdax peaked
at 714 and 744 MB; mmft decodes on several threads, so the queue filled and mdax peaked at
1,419 and 1,243 MB while finishing in 80 s rather than 124 to 132 s. Cutting the queue to 32 batches (the only change,
built from mdax d1bdb3f) brought the mmft build to 816 and 819 MB at the same speed. The 70 to 100 MB
left over is close to what mmft's reader holds with 16 workers on its own (79 MB, `r_raw_t16_w16`).
With 8 workers the workers are slower than either reader and both builds fill the queue
(1,443 and 1,474 MB). The fix belongs in mdax; it has a hub note with these numbers.

Two limits. The sweep ran on another node (node-14-23), where both builds took 210 to 300 s
and the needletail build peaked at 527 MB; I reproduced the pattern there, not its exact
numbers. And I did not run the shorter queue on the ONT reads, which are plain gzip: there
mmft's own reader holds 0.24 GB at 16 threads (`r_ont_t16_w16`), so it accounts for a fair part
of the 0.3 GB rise on `celegans_wga`, and the queue presumably for the rest of the 0.7 GB on
`aphelenchoides`.

One correction for mdax's records: its `dev/golden/README.md` says the full-size sweep ran at 8
threads, but the jobs were submitted with `bq -n 16`, so mdax ran with `-t 16`.

== mmft's own share

#figure(
  tsv-table(read("../bench/mem/results1.tsv"), cols: ("run", "wall_s", "maxrss_MB", "peak_anon_MB")),
  caption: [LSF job 668123, node-14-12, 8 cores. `bgzf` is the ToL HiFi file of the same
  specimen (`…bc2078.trim.fasta.gz`, BGZF, 2.4 GB; the same 1.39 M reads); `gz` the first 3 GB of its reads as plain
  gzip (`gzip -1`). `A2` is `MALLOC_ARENA_MAX=2`, `T` the fixed mmap threshold; `m_` rows are mdax
  at `-t 8`.],
) <tab-reader>

Reading the whole 10.3 Gb of HiFi through the BGZF reader peaks at 11 MB on one thread and 40 MB
on eight, within the documented 6 MiB per thread. The plain-gzip reader, which
guesses where deflate blocks start in 512 KiB chunks and holds the guesses as 2-byte symbols,
needs more: 19 MB on one thread, 152 MB on eight (`r_gz_t8`), and on the ONT FASTQ 126 MB on
eight and 225 MB on sixteen threads. About half of that is glibc keeping freed buffers in its
heap after raising its mmap threshold: with the threshold fixed, the same runs need 76 and
101 MB. Capping glibc at two arenas saves less (152 to 127 MB on the reader, nothing on mdax)
and made mdax 2.5 to 2.9 times slower.

If this is worth reducing, the options in mmft are to keep plain-gzip decoding to 8 threads
(16 threads read the ONT file in 7.9 s against 10.4 s, for 100 MB more), to bound the pool of
symbol buffers more tightly, or to set the mmap threshold in the `mmft` binary itself (a
`mallopt` call; library users keep their own allocator). None is urgent: at 0.1 to 0.2 GB it is
a small share of any job that reads 7 GB of gzip on 16 threads.

= A progress hook in the readers

mmkt and mmhm want their progress lines to show a percentage and the time left for `.gz` input.
mmio's convention is to count compressed bytes by wrapping the `File` before the decoder, but
mmft opens and decodes the file itself (and decodes plain gzip from a memory map, with no
`Read` underneath at all), so a caller cannot do that. Every way mmft reads a file already knows
how far it has got in the compressed bytes:

#table(
  columns: 4,
  table.header[*Input*][*How mmft reads it*][*Where to count*][*Granularity*],
  [plain file], [memory map, `Reader`], [`Reader::release`, which already runs as the read position passes each 16 MiB], [16 MiB],
  [plain gzip file], [memory map, decoded in order with guessed chunks (`gzip.rs`)], [`Done::before`, called once per chunk in order], [512 KiB, at most `threads` chunks ahead],
  [BGZF file], [`File` into the `ParReader` producer thread], [a counting wrapper on the `File`], [per read; about 10 MB ahead at 8 threads],
  [zstd file; anything on stdin], [`File` or stdin into a stream decoder], [a counting wrapper under the decoder], [per read],
  [`scan`], [its own map or stream], [per 4 MiB chunk, or the wrapper], [4 MiB],
  [`fasta_pieces`, `fastq_map`, `fastq_records`], [the reader's map, in chunks on threads], [as each chunk is merged on the calling thread], [4 MiB],
)

The decoding threads start when the file is opened, so the hook has to be given then, not set
afterwards. I would make it a plain callback, `Fn(u64) + Send + Sync`, called with the number of
new compressed bytes, rather than an `mmio::log::Progress`: mmft's API then does not tie its
version to mm-io's, and any progress display can use it. A caller writes
`mmft::open_with_progress(path, threads, move |n| p.add(n))` with
`p = progress("reading", Some(file_size), Unit::Bytes)`; `io::input::open` and `scan` need the
same option (mmhm uses `input::open`), which suggests a small builder rather than three more
functions. The CLI would use it too: one progress line per run over all the inputs. Stdin has no
total, so it shows a count and a rate.

Tests would check that the bytes counted at the end equal the file's size for every kind of
input (plain, plain gzip, BGZF, zstd, stdin, an empty file), through `Reader::next`, `scan`,
`fasta_pieces` and `fastq_map`. Overhead should be nil (mmio measured one `add` at 2 ns, and
these calls come per chunk, block or buffered read, never per record), but the handover's gate, under 1% on
`mmft stats` over a 3 Gb FASTA, needs measuring in a job. Effort: two or three days.

= Candidate commands

The candidates (`tab`, `sum`, `common`/`cmp`, `locate -m`, `concat`, `orfs`, `comp -W`, PyO3
bindings) came from a keyword search in November whose categories were loose, so I asked for
evidence again: a search of 52 past Claude sessions' transcripts (51,419 shell commands,
2026-08-22 to 12-16), leaving out mmft's own repo, where seqkit is the reference, and splitting
at mmft 0.4.0 (11-28). Since 0.4.0, outside its repo, mmft was called 866 times in 23 sessions
and seqkit or seqtk hardly at all. Python one-offs that parse FASTA fell from 310 commands in 15
sessions to 63 in 11.

#table(
  columns: 4,
  table.header[*Candidate*][*Demand found*][*Covered already*][*Verdict*],
  [`orfs` (as EMBOSS getorf)], [hand-written six-frame ORF scanners: 11 commands and 10 scripts in 2 sessions (telomere and TE work, Oct to Nov), feeding hmmsearch; getorf and orfipy are not installed and EMBOSS has no module], [`translate -f 6` gives frames but no coordinates], [worth doing (M)],
  [`tab` (seqkit fx2tab)], [8 calls in 5 sessions, all before 0.4.0, all ID and length or GC], [`comp` prints ID, length, base counts, GC and masked %], [at most a sequence column (S)],
  [`cmp`/`common`], [about 3 Python set comparisons across files; no seqkit common], [`dedup` hashes sequences already], [maybe (S): same / only in A / only in B],
  [`sum` (seqkit sum)], [none outside mmft's repo; FASTA files were compared with `cmp` or md5sum], [no], [fold into `cmp`, or skip],
  [`comp -W`], [none outside mmft's repo], [`skew` and `windows`; fasta_windows], [skip],
  [`locate -m`], [none], [exact and IUPAC matching], [skip],
  [`concat`], [none], [`merge` does something else], [skip until a project needs it],
  [PyO3 bindings], [about 27 hand-written Python FASTA readers in 5 projects; none said to be slow; no pyfastx or Biopython in pipelines], [no], [no evidence yet],
)

The search found one more small gap: selecting records by a pattern in the sequence (as
`seqkit grep -s`), used once in the telomere work; `mmft grep` matches IDs and headers and
`locate` reports hits rather than records. The counts are from regular-expression matches over
transcripts and cover only five weeks since 0.4.0, so they show where demand is, not its size.

= What next

The memory needs no change in mmft; mdax should cut its queue. The progress hook is the next
library feature with users waiting for it (mmkt, mmhm), and `orfs` the one command with
demonstrated demand. Trimming the plain-gzip reader's memory can wait.
