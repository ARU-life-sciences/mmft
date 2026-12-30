#!/usr/bin/env bash
# Builds the reference for bench/hexamer: Durbin's hexamer and hextable at
# commit d337883, as published (hexamer, hextable) and with two one-line fixes
# (hexamer_b2: the middle base of an odd-length sequence is complemented;
# hextable_b1: -2 opens FILE2), which mmft --classic and mmft hextable -2 match.
#   bench/hexamer/build_ref.sh SRC OUT     SRC: a clone of richarddurbin/hexamer
set -euo pipefail
src=$1 out=$2
mkdir -p "$out"
cp "$src"/hexamer.c "$src"/hextable.c "$src"/readseq.c "$src"/readseq.h "$src"/worm.coding "$src"/AH6.dna "$out"/
cd "$out"
cc -O2 -o hexamer hexamer.c readseq.c 2>/dev/null
cc -O2 -o hextable hextable.c readseq.c -lm 2>/dev/null
sed 's/for (i = 0 ; i < len-1-i ; ++i)/for (i = 0 ; i <= len-1-i ; ++i)/' hexamer.c > hexamer_b2.c
grep -q 'i <= len-1-i' hexamer_b2.c
awk '{print} /^      nHex2 = 4096 ;$/ {print "      if (!(fil = fopen (file2, \"r\"))) die (\"Failed to open fasta file %s\", file2) ;"}' hextable.c > hextable_b1.c
grep -q 'fopen (file2' hextable_b1.c
cc -O2 -o hexamer_b2 hexamer_b2.c readseq.c 2>/dev/null
cc -O2 -o hextable_b1 hextable_b1.c readseq.c -lm 2>/dev/null
./hextable -o worm.hex worm.coding > /dev/null
./hextable -n -o worm_n.hex worm.coding > /dev/null
echo "built in $out"
