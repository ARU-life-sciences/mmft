#!/bin/bash
# Real-genome check and timing of `mmft orfs` against EMBOSS getorf 6.6.0:
# both outputs must be byte-identical (getorf's trailing header space taken
# off), in three modes, ORFs of >= 300 nt.
#
#   bq -n 8 -m 8G -t 3h -J orfs_genome -- bench/orfs/genome.sh DIR
#
# DIR has bin/mmft_orfs (a frozen copy of the build) and g.fa; writes
# DIR/orfs_genome.tsv.
set -euo pipefail
C=$1
G=${GETORF:-/software/team301/EMBOSS-6.6.0/emboss/getorf}
M=$C/bin/mmft_orfs
cd "$C"
w=$(mktemp -d)
trap 'rm -rf "$w"' EXIT
"$M" --version
printf 'find\ttool\tthreads\tseconds\tmax_rss_kb\torfs\tidentical\n' > orfs_genome.tsv
for mode in "0:" "1:-s" "3:-s -n"; do
  find=${mode%%:*}
  flags=${mode#*:}
  /usr/bin/time -f '%e %M' -o "$w/t" "$G" -sequence g.fa -outseq stdout -find "$find" -minsize 300 -auto 2>/dev/null |
    sed 's/ $//' > "$w/g.out"
  read -r s m < <(tail -1 "$w/t")
  n=$(grep -c '^>' "$w/g.out")
  printf '%s\tgetorf\t1\t%s\t%s\t%s\t-\n' "$find" "$s" "$m" "$n" >> orfs_genome.tsv
  for j in 1 8; do
    # shellcheck disable=SC2086
    /usr/bin/time -f '%e %M' -o "$w/t" "$M" --quiet -j "$j" orfs $flags -m 300 g.fa > "$w/m.out"
    read -r s m < <(tail -1 "$w/t")
    n=$(grep -c '^>' "$w/m.out")
    same=$(cmp -s "$w/g.out" "$w/m.out" && echo yes || echo no)
    printf '%s\tmmft\t%s\t%s\t%s\t%s\t%s\n' "$find" "$j" "$s" "$m" "$n" "$same" >> orfs_genome.tsv
    if [ "$same" = no ]; then
      echo "find $find -j $j: first difference" >&2
      cmp "$w/g.out" "$w/m.out" >&2 || true
      diff "$w/g.out" "$w/m.out" | head -6 >&2 || true
    fi
  done
done
cat orfs_genome.tsv
