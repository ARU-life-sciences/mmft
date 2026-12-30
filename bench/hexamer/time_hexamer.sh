#!/usr/bin/env bash
# Times Durbin's hexamer (hexamer_b2) against mmft hexamer on one genome, and
# checks that mmft --classic writes what hexamer writes.
#   bench/hexamer/time_hexamer.sh REF GENOME TABLE OUTDIR    (REF from build_ref.sh)
# MMFT=path/to/mmft for a given build, J=threads for the threaded runs (8). Prints one TSV line per run:
#   run  threads  seconds  max_rss_MB  segments
set -euo pipefail
ref=$1 genome=$2 table=$3 out=$4
mmft=${MMFT:-mmft} J=${J:-8}
mkdir -p "$out"
# hexamer reads plain FASTA only; a gzip genome is decoded once, up front
fa=$genome
if [ "$(head -c2 "$genome" | od -An -tx1 | tr -d ' ')" = 1f8b ]; then
  fa=$out/genome.fa
  "$mmft" seq --quiet -w 0 "$genome" > "$fa"
fi
run() {  # NAME THREADS OUTFILE CMD...
  local name=$1 j=$2 o=$3; shift 3
  /usr/bin/time -f '%e %M' -o "$out/time.txt" "$@" > "$o"
  read -r s kb < "$out/time.txt"
  printf '%s\t%s\t%s\t%d\t%d\n' "$name" "$j" "$s" $((kb / 1024)) "$(grep -vc '^#' "$o" || true)"
}
printf 'run\tthreads\tseconds\tmax_rss_MB\tsegments\n'
run hexamer 1 "$out/c.gff" "$ref/hexamer_b2" -T 20 -F worm "$table" "$fa"
run mmft_classic 1 "$out/m.classic.gff" "$mmft" hexamer --quiet -j 1 --classic -T 20 -F worm "$table" "$fa"
run mmft_classic "$J" "$out/m.classic8.gff" "$mmft" hexamer --quiet -j "$J" --classic -T 20 -F worm "$table" "$fa"
run mmft 1 "$out/m.gff3" "$mmft" hexamer --quiet -j 1 -T 20 "$table" "$fa"
run mmft "$J" "$out/m8.gff3" "$mmft" hexamer --quiet -j "$J" -T 20 "$table" "$fa"
cmp "$out/c.gff" "$out/m.classic.gff" && echo "# mmft --classic = hexamer: identical"
cmp "$out/m.classic.gff" "$out/m.classic8.gff" && cmp "$out/m.gff3" "$out/m8.gff3" && echo "# -j 1 = -j $J: identical"
rm -f "$out/time.txt" "$out/genome.fa"
