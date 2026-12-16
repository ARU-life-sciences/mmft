#!/bin/bash
# Overhead of the progress hook: mmft 0.8.0 (built from the tag with the same toolchain) against
# the new build, same node, alternating
# order, 7 runs each; median wall time. Usage: progress.sh DIR (with DIR/bin/mmft_{080,new}).
set -euo pipefail
C=$1; B=$C/bin; cd $C
G=/lustre/scratch122/tol/data/9/d/1/e/3/e/Vanessa_atalanta/assembly/release/ilVanAtal1.2/insdc/GCA_905147765.2.fa.gz
H=/lustre/scratch122/tol/data/4/a/5/c/f/a/Caenorhabditis_elegans/genomic_data/nrCaeEleg92/pacbio/fasta/m84093_260109_210452_s1.ccs.bc2078.trim.fasta.gz
[ -s g8.fa ] || { $B/mmft_080 --quiet flatten $G > g.fa; for i in 1 2 3 4 5 6 7 8; do cat g.fa; done > g8.fa; }
[ -s g8.fa.gz ] || gzip -1 -c g8.fa > g8.fa.gz
out=$C/progress.tsv; echo -e "case\tbuild\trun\twall_s\tmaxrss_kb" > $out
bench() { # NAME ARGS...
  local name=$1; shift
  for b in 080 new; do $B/mmft_$b --quiet "$@" > /dev/null; done   # warm the page cache
  for i in 1 2 3 4 5 6 7; do
    for b in $( ((i % 2)) && echo "080 new" || echo "new 080"); do
      /usr/bin/time -f '%e %M' -o t.$b $B/mmft_$b --quiet -j 8 "$@" > /dev/null
      read -r e m < t.$b; echo -e "$name\t$b\t$i\t$e\t$m" >> $out
    done
  done
}
bench plain_stats stats g8.fa
bench plain_seq seq -m 1000000 -i g8.fa
bench plain_dedup dedup g8.fa
bench plain_translate translate g.fa
bench bgzf_stats stats $H
bench bgzf_seq seq -m 100000 -i $H
bench gzip_stats stats g8.fa.gz
bench gzip_seq seq -m 1000000 -i g8.fa.gz
rm -f t.080 t.new
python3 - "$out" <<'PY'
import sys, statistics as st, collections
rows=[l.rstrip('\n').split('\t') for l in open(sys.argv[1])][1:]
d=collections.defaultdict(list)
for c,b,i,w,m in rows: d[(c,b)].append(float(w))
print("case\tmedian_080_s\tmedian_new_s\tchange_pct")
for c in dict.fromkeys(r[0] for r in rows):
    a,n=st.median(d[(c,'080')]),st.median(d[(c,'new')])
    print(f"{c}\t{a:.2f}\t{n:.2f}\t{100*(n-a)/a:+.1f}")
PY
