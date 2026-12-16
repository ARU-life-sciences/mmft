#!/bin/bash
# Peak memory of reading gzip/BGZF through mmft (readmem, mdax) vs needletail.
set -uo pipefail
W=/lustre/scratch122/tol/teams/blaxter/users/mb39/ctmp/mmft-mem; cd $W; B=$W/bin
H=/lustre/scratch122/tol/data/4/a/5/c/f/a/Caenorhabditis_elegans/genomic_data/nrCaeEleg92/pacbio/fasta/m84093_260109_210452_s1.ccs.bc2078.trim.fasta.gz
export TMPDIR=/tmp
G=$W/sub.fa.gz      # plain gzip: the first 3 GB of the reads, gzip -1
[ -s $G ] || zcat $H | head -c 3000000000 | gzip -1 > $G
out=$W/results1.tsv
echo -e "run\twall_s\tmaxrss_MB\tpeak_anon_MB\tpeak_file_MB\tprobe_out" > $out
# run LABEL ENV CMD...: wall time and max RSS (time), peak RssAnon/RssFile (sampled /proc every 0.2 s)
run() {
  local label=$1 envs=$2; shift 2
  env $envs /usr/bin/time -f '%e %M' -o $W/t.$label "$@" > $W/o.$label 2>/dev/null &
  local tp=$! pid="" a=0 f=0
  sleep 0.05; pid=$(pgrep -P $tp | head -1)
  while kill -0 $tp 2>/dev/null; do
    if [ -n "$pid" ] && [ -r /proc/$pid/status ]; then
      read -r x y < <(awk '/^RssAnon/{a=$2} /^RssFile/{f=$2} END{print a+0, f+0}' /proc/$pid/status 2>/dev/null)
      [ "${x:-0}" -gt $a ] && a=$x; [ "${y:-0}" -gt $f ] && f=$y
    else pid=$(pgrep -P $tp | head -1); fi
    sleep 0.2
  done
  wait $tp
  read -r e m < $W/t.$label
  echo -e "$label\t$e\t$((m/1024))\t$((a/1024))\t$((f/1024))\t$(tr '\n' ' ' < $W/o.$label | cut -c1-80)" >> $out
  rm -f $W/t.$label $W/o.$label
}
N=env  # no extra environment
A=MALLOC_ARENA_MAX=2
T=MALLOC_MMAP_THRESHOLD_=131072
# the reader alone, BGZF (the HiFi file as mdax read it)
run r_bgzf_t1      $N $B/readmem $H 1
run r_bgzf_t2      $N $B/readmem $H 2
run r_bgzf_t4      $N $B/readmem $H 4
run r_bgzf_t8      $N $B/readmem $H 8
run r_bgzf_t8_A2   $A $B/readmem $H 8
run r_bgzf_t8_T    $T $B/readmem $H 8
# with 8 workers taking batches of reads, as mdax does
run r_bgzf_t1_w8   $N $B/readmem $H 1 8
run r_bgzf_t8_w8   $N $B/readmem $H 8 8
run r_bgzf_t8_w8_A2 $A $B/readmem $H 8 8
run r_bgzf_t8_w8_T $T $B/readmem $H 8 8
# plain gzip
run r_gz_t1        $N $B/readmem $G 1
run r_gz_t8        $N $B/readmem $G 8
run r_gz_t8_A2     $A $B/readmem $G 8
run r_gz_t8_T      $T $B/readmem $G 8
run r_gz_t1_w8     $N $B/readmem $G 1 8
run r_gz_t8_w8     $N $B/readmem $G 8 8
run r_gz_t8_w8_A2  $A $B/readmem $G 8 8
# mdax itself on the HiFi BGZF file, 8 threads, as the sweep ran it
for v in needletail mmft; do
  run m_${v}       $N $B/mdax_$v $H --mode balanced -t 8 -o /dev/null -r /dev/null
done
run m_mmft_A2      $A $B/mdax_mmft $H --mode balanced -t 8 -o /dev/null -r /dev/null
run m_mmft_T       $T $B/mdax_mmft $H --mode balanced -t 8 -o /dev/null -r /dev/null
run m_needletail_A2 $A $B/mdax_needletail $H --mode balanced -t 8 -o /dev/null -r /dev/null
rm -f $G
echo "host $(hostname)" >> $out
