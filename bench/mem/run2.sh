#!/bin/bash
# Peak memory of reading gzip/BGZF through mmft (readmem, mdax) vs needletail.
set -uo pipefail
W=/lustre/scratch122/tol/teams/blaxter/users/mb39/ctmp/mmft-mem; cd $W; B=$W/bin
H=/lustre/scratch122/tol/data/4/a/5/c/f/a/Caenorhabditis_elegans/genomic_data/nrCaeEleg92/pacbio/fasta/m84093_260109_210452_s1.ccs.bc2078.trim.fasta.gz
export TMPDIR=/tmp
out=$W/results2.tsv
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
T=MALLOC_MMAP_THRESHOLD_=131072
U=/lustre/scratch122/tol/teams/blaxter/users/mb39
R=$U/mdax_celegans_rerun/reads/nrCaeEleg92_raw.fasta.gz
O=$U/mdax_single_nematode_benchmark/reads/celegans_wga.fastq.gz
M="--mode balanced -o /dev/null -r /dev/null"
# the sweep's conditions: raw HiFi (BGZF), -t 16, ref new new ref
run m_ref_t16_a   $N $B/mdax_needletail $R $M -t 16
run m_new_t16_a   $N $B/mdax_mmft $R $M -t 16
run m_new_t16_b   $N $B/mdax_mmft $R $M -t 16
run m_ref_t16_b   $N $B/mdax_needletail $R $M -t 16
run m_new_t16_T   $T $B/mdax_mmft $R $M -t 16
# mdax's reader queue cut from 512 batches of 256 reads to 32 (same commit otherwise)
run m_cap32_t16_a $N $B/mdax_mmft_cap32 $R $M -t 16
run m_cap32_t16_b $N $B/mdax_mmft_cap32 $R $M -t 16
run m_ref_t8      $N $B/mdax_needletail $R $M -t 8
run m_new_t8      $N $B/mdax_mmft $R $M -t 8
# the reader alone on the raw HiFi file and on the ONT plain-gzip FASTQ
run r_raw_t16_w16 $N $B/readmem $R 16 16
run r_ont_t1      $N $B/readmem $O 1
run r_ont_t8      $N $B/readmem $O 8
run r_ont_t16     $N $B/readmem $O 16
run r_ont_t16_T   $T $B/readmem $O 16
run r_ont_t16_w16 $N $B/readmem $O 16 16
echo "host $(hostname)" >> $out
