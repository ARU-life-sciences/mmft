#!/usr/bin/env bash
# How well hexamer tables find annotated coding sequence on a held-out sequence.
#   bench/hexamer/eval_genome.sh GENOME ANNOT.gff3[.gz] TEST OUTDIR
# Trains tables on the CDS of every other sequence (EXCLUDE="seq ..." leaves more
# out, e.g. the mitochondrion), one transcript per gene (the longest):
#   all        every gene
#   n100 ...   seeded samples of 100, 300, 1000 and 3000 genes
#   llr        all genes, -2 against the non-coding sequence (all but CDS)
# plus TABLES="name=path ..." given ready-made. Scans TEST with each at several
# -T (--best at 10 to 40 for 'all' and 'llr', --classic for 'all' and TABLES)
# and scores the segments with eval_annotation.py. As a control for chance segments, scans TEST reversed (not
# complemented: the same composition and repeats, no real codons) into control.tsv,
# and says where the segments of 'all' and 'llr' fall in breakdown.tsv.
# MMFT=path/to/mmft, BEDTOOLS=path/to/bedtools, J=threads. Writes OUTDIR/results.tsv and the tables' logs.
set -euo pipefail
genome=$1 annot=$2 test=$3 out=$4
mmft=${MMFT:-mmft} J=${J:-4} bedtools=${BEDTOOLS:-bedtools}
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$out/seg"
cd "$out"
q() { "$mmft" --quiet -j "$J" "$@"; }

# training annotation: everything but TEST and EXCLUDE
skip=" $test ${EXCLUDE:-} "
# (pseudogenes' CDS, pseudo=true in NCBI's GFF3, are left out of both: their stops are real)
zcat -f "$annot" | awk -F'\t' -v skip="$skip" '/^#/ || (index(skip, " " $1 " ") == 0 && !($3 == "CDS" && /pseudo=true/))' > train.gff3
zcat -f "$annot" | awk -F'\t' -v t="$test" '$1 == t && $3 == "CDS" && !/pseudo=true/' > test.cds.gff3
q features -G "$genome" train.gff3 > train_cds.fa
# the longest transcript of each gene, in gene order
q flatten train_cds.fa | paste - - | awk -F'\t' '
  { g = $1; if (match($1, / gene=[^ ]+/)) g = substr($1, RSTART + 6, RLENGTH - 6)
    if (length($2) > len[g]) { len[g] = length($2); h[g] = $1; s[g] = $2 } }
  END { for (g in h) print g "\t" h[g] "\t" s[g] }' | sort -t$'\t' -k1,1 | awk -F'\t' '{print $2; print $3}' > train.fa
for k in 100 300 1000 3000; do q sample -n $k --seed 1 train.fa > n$k.fa; done
# non-coding background: the training sequences outside every CDS
q len "$genome" | awk -v skip="$skip" 'index(skip, " " $1 " ") == 0' | sort -k1,1 > train.genome
awk -F'\t' '$3 == "CDS" {print $1 "\t" $4 - 1 "\t" $5}' train.gff3 | sort -k1,1 -k2,2n | "$bedtools" merge > train.cds.bed
"$bedtools" complement -i train.cds.bed -g train.genome > train.noncoding.bed
q extract -b train.noncoding.bed "$genome" > noncoding.fa

declare -A tab
for k in all n100 n300 n1000 n3000; do
  f=train.fa; [ $k = all ] || f=$k.fa
  "$mmft" hextable -j "$J" "$f" > $k.hex 2> $k.log
  tab[$k]=$k.hex
done
"$mmft" hextable -j "$J" -2 noncoding.fa train.fa > llr.hex 2> llr.log
tab[llr]=llr.hex
for x in ${TABLES:-}; do tab[${x%%=*}]=${x#*=}; done

q extract "$genome" "$test" > test.fa
{ echo ">${test}_reversed"; q flatten test.fa | tail -n +2 | rev; } > test.rev.fa
first=1
for k in all n100 n300 n1000 n3000 llr ${TABLES:+$(for x in $TABLES; do echo ${x%%=*}; done)}; do
  mkdir -p seg/$k
  files=()
  for t in 10 20 30 40 60 80; do
    q hexamer -T $t "${tab[$k]}" test.fa > seg/$k/T$t.gff3
    files+=(seg/$k/T$t.gff3)
  done
  if [ $k = all ] || [ $k = llr ]; then
    for t in 10 20 30 40; do
      q hexamer --best -T $t "${tab[$k]}" test.fa > seg/$k/best.T$t.gff3
      files+=(seg/$k/best.T$t.gff3)
    done
  fi
  if [ $k = all ] || [[ " ${TABLES:-} " == *" $k="* ]]; then
    for t in 20 40; do
      q hexamer --classic -T $t "${tab[$k]}" test.fa > seg/$k/classic.T$t.gff
      files+=(seg/$k/classic.T$t.gff)
    done
  fi
  python3 "$here/eval_annotation.py" test.fa test.cds.gff3 $k "${files[@]}" | { [ $first = 1 ] && cat || tail -n +2; }
  first=0
done > results.tsv
mb=$(q len test.fa | awk '{print $2 / 1e6}')
for k in all ${TABLES:+$(for x in $TABLES; do echo ${x%%=*}; done)}; do
  for t in 10 20 30 40 60 80; do
    q hexamer -T $t "${tab[$k]}" test.rev.fa | awk -v k=$k -v t=$t -v mb=$mb -F'\t' \
      '!/^#/ {n++; bp += $5 - $4 + 1} END {printf "%s\t%s\t%d\t%d\t%.2f\n", k, t, n, bp, n / mb}'
  done
done | { printf 'table\tT\tsegments\tsegment_bp\tper_Mb\n'; cat; } > control.tsv
# where segments fall: over a CDS on their strand, only on the other strand (and
# then whether a segment on the CDS's strand over them scores higher), or over no
# CDS (and then inside a gene's span, or a pseudogene's); 'all+best' is --best
awk -F'\t' -v OFS='\t' '{print $1, $4 - 1, $5, ".", ".", $7}' test.cds.gff3 | sort -k2,2n > test.cds.bed
zcat -f "$annot" | awk -F'\t' -v t="$test" -v OFS='\t' '$1 == t && $3 == "gene" && !/pseudo=true/ {print $1, $4 - 1, $5}' | sort -k2,2n > test.genes.bed
zcat -f "$annot" | awk -F'\t' -v t="$test" -v OFS='\t' '$1 == t && ($3 == "pseudogene" || /pseudo=true/) {print $1, $4 - 1, $5}' | sort -k2,2n > test.pseudo.bed
for k in all llr all+best llr+best; do
  f=T; [ "${k#*+}" = best ] && f=best.T
  for t in 20 40; do
    grep -v '^#' seg/${k%+*}/$f$t.gff3 | awk -F'\t' -v OFS='\t' '{print $1, $4 - 1, $5, NR, $6, $7}' | sort -k2,2n > s.bed
    "$bedtools" intersect -s -u -a s.bed -b test.cds.bed > s.same.bed
    "$bedtools" intersect -s -v -a s.bed -b test.cds.bed | "$bedtools" intersect -u -a - -b test.cds.bed > s.other.bed
    "$bedtools" intersect -v -a s.bed -b test.cds.bed > s.none.bed
    out=$("$bedtools" intersect -S -wa -wb -a s.other.bed -b s.same.bed |
      awk '{if ($11 > m[$4]) m[$4] = $11; s[$4] = $5} END {for (k in s) if (m[k] > s[k]) n++; print n + 0}')
    printf '%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n' $k $t $(wc -l < s.bed) $(wc -l < s.same.bed) \
      $(wc -l < s.other.bed) "$out" $(wc -l < s.none.bed) \
      $("$bedtools" intersect -u -a s.none.bed -b test.genes.bed | wc -l) \
      $("$bedtools" intersect -u -a s.none.bed -b test.pseudo.bed | wc -l)
  done
done | { printf 'table\tT\tsegments\tcds_same_strand\tcds_other_strand_only\toutscored_there\tno_cds\tno_cds_in_gene\tno_cds_in_pseudogene\n'; cat; } > breakdown.tsv
rm -f s.bed s.same.bed s.other.bed s.none.bed
echo "training genes: $(grep -c '^>' train.fa); test CDS bp: $(awk -F'\t' '{print $1 "\t" $4 - 1 "\t" $5}' test.cds.gff3 | sort -k2,2n | "$bedtools" merge | awk '{s += $3 - $2} END {print s}')"
