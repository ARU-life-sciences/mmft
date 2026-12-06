#!/bin/bash
# Real-data check and timing of mmft::fasta_pieces against Reader::next
# (examples/pieces.rs): a ToL genome as BGZF, plain (mapped) and plain gzip
# (a stream), and 2M UniProt proteins (many short records). Every run must
# give the same per-record length, G+C and raw-byte hash as Reader::next;
# then again counting only bases (PIECES_WORK=len), for what the pieces
# themselves cost. Results of 2026-12-06 (farm22-agentic1): bench/pieces.tsv.
#
#   cargo build --release --example pieces
#   bq -q yesterday -n 6 -m 8G -t 2h -J pieces -- "$PWD/bench/pieces.sh" OUTDIR
#
# OUTDIR (on Lustre) gets a frozen copy of the binary, the inputs and
# results.tsv; delete the inputs afterwards.
set -euo pipefail
out=$1
here=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$out"
cp "$here/target/release/examples/pieces" "$out/pieces"
export TMPDIR=/tmp
genome=/lustre/scratch122/tol/data/a/0/6/0/2/5/Amphipyra_perflua/assembly/release/ilAmpPerf1.hap1.1/insdc/GCA_986449155.1.fa.gz
prot=/lustre/scratch122/tol/resources/uniprot_reference_proteomes/2026_04/reference_proteomes.fasta.gz
cp "$genome" "$out/genome.fa.gz"
gzip -dc "$genome" > "$out/genome.fa"
gzip -1 -c "$out/genome.fa" > "$out/genome.gz"
mmft head -n 2000000 "$prot" > "$out/prot.fa"
mmft stats "$out/genome.fa" "$out/prot.fa" > "$out/stats.tsv"
printf 'work\tfile\tmethod\tthreads\tseconds\trecords\tbases\toutputs\tsame\n' > "$out/results.tsv"
for work in hash len; do
    for f in genome.fa.gz genome.fa genome.gz prot.fa; do
        # twice, the first to warm the page cache
        PIECES_WORK=$work "$out/pieces" "$out/$f" 1 > /dev/null
        PIECES_WORK=$work "$out/pieces" "$out/$f" 1 2 4 6 |
            awk -v w="$work" -v o="$out/" '/^file/ {next}
                {if (index($0, o) == 1) $0 = substr($0, length(o) + 1); print w "\t" $0}' |
            tee -a "$out/results.tsv"
    done
done
