# `mmft orfs` against EMBOSS getorf

`mmft orfs` is meant to write what getorf 6.6.0 writes, byte for byte, apart
from the differences listed below. Two scripts check that.

`vs_getorf.py` is a seeded differential test. Each case draws a random FASTA
(1 to 5 records of 1 to 5,000 bases, stop-rich or stop-poor, some N and
lowercase, several line widths, with and without descriptions) and random
settings: all four modes, `-m`/`-M`, every table EMBOSS has, circular or
not, both strands or forward only, with or without `--no-met`. It then
compares the two outputs. A failing case is reported with both commands and
the first differing line, and `--keep DIR` saves its input.

```sh
python3 bench/orfs/vs_getorf.py --seed 1 --iters 400            # 0 different expected
python3 bench/orfs/vs_getorf.py --seed 1 --iters 300 --iupac    # explains each difference
MMFT=frozen/mmft python3 bench/orfs/vs_getorf.py ...             # a frozen build
bq -a 1-8 -m 1G -t 2h -J orfs_fuzz -- 'TMPDIR=/tmp python3 bench/orfs/vs_getorf.py --seed $((100+LSB_JOBINDEX)) --iters 400'
```

With `--iupac` the sequences also carry IUPAC codes. The harness translates
all 3,375 IUPAC codons with both tools (`transeq`, `mmft translate`) for
every table. A difference then counts as explained only when two things
hold. Every differing residue must be on a codon that the two translate
differently. Every ORF that only one tool reports must have, in its frame
between the last stop both tools see and its own end, a codon that only one
of them calls a stop. A planted residue change or a dropped ORF fails this
check (33 of 33 each).

`genome.sh` runs both tools on a whole genome in three modes (ORFs of at least
300 nt), checks that the outputs are identical and times them. It writes
`genome_results.tsv`.

## Results (2026-12-16)

The random cases: 8 seeds of 400 gave 3,200 cases and 294,000 ORFs, all
byte-identical. With `--iupac`, 6 seeds of 300 gave 1,800 cases: 1,315 were
identical and the other 485 were all explained by the ambiguous codons, with
none left over.

The genome was *Vanessa atalanta* (370 Mb, 8 threads on one LSF node). All
three modes were byte-identical:

| mode | ORFs | getorf | mmft -j 1 | mmft -j 8 |
|---|---:|---:|---:|---:|
| stop to stop, protein | 125,359 | 32.3 s, 434 MB | 13.5 s, 68 MB | 2.7 s, 353 MB |
| start to stop, protein (`-s`) | 43,949 | 23.7 s, 434 MB | 8.4 s, 81 MB | 2.4 s, 372 MB |
| start to stop, nucleotides (`-s -n`) | 43,949 | 26.2 s, 434 MB | 11.3 s, 68 MB | 2.3 s, 354 MB |

## Where mmft differs on purpose

- **Ambiguous codons.** mmft gives an amino acid, or a stop, only when every
  reading of the codon agrees; otherwise it gives X. EMBOSS resolves
  ambiguity only in the third base, plus one codon per amino acid: the
  union of all that amino acid's codons, which is sometimes wrong. In the
  standard code EMBOSS gives ATS=I, TRR=stop, YTN=L, WSN=S and MGN=R, though
  each also reads as another amino acid. It gives X for ATW (I), TRA (stop),
  YTA, YTG and YTR (L), and MGA, MGG and MGR (R). Stops that differ move ORF
  boundaries.
- **Gaps.** getorf deletes '-' before it starts, so its positions skip gaps.
  mmft counts '-' as a position, as `mmft extract` does.
- **U.** getorf writes U as T in nucleotide output; mmft writes bases as read.
- **Headers.** getorf ends a header with a space when the record has no
  description; mmft doesn't. The harness removes that space before comparing.
- **Stop-free frames of circular sequences.** getorf reports such a frame
  three times round, translated with its dangling bases; mmft does the same.
  But getorf tests frame 3 against `>= maxsize` where frames 1 and 2 have
  `<=`, so it almost never reports frame 3, and it writes the protein even
  with `-find 2`. mmft reports frame 3 by the same test as the others and
  writes nucleotides with `-n`. The harness leaves these reports out of both
  outputs before comparing, where they differ, and renumbers.
- **Start codons of tables 3 and 13.** EMBOSS's tables predate NCBI's: it
  lacks GTG in table 3, and TTG, ATA and GTG in table 13. mmft uses NCBI's,
  so the harness runs start-to-stop cases only on the other tables.
- **`-m` above `-M`.** getorf reports nothing; mmft stops with an error.

An ORF longer than its circular sequence (possible on a circle shorter than
the ORF, since getorf scans three copies) has END more than the length past
START, and `mmft extract -c -b` cuts only one turn of it.
