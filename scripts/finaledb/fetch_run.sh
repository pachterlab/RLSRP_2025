#!/usr/bin/env bash
# Download one SRA run from the NCBI public S3 mirror (aria2c, parallel range requests) and convert it
# to paired FASTQ with short deflines. Snyder et al. 2016 runs are reference-compressed against hs37d5;
# the refseq objects (REFSEQ_DIR, as fetched once by prefetch) are linked next to the .sra so that
# fasterq-dump resolves them locally.
# usage: fetch_run.sh RUN BATCH_DIR     env: TOOLS_BIN REFSEQ_DIR FASTERQ_THREADS ARIA_CONN
set -uo pipefail
r=$1; B=$2
: "${TOOLS_BIN:=$HOME/miniconda3/envs/vk_tools/bin}"; : "${FASTERQ_THREADS:=8}"; : "${ARIA_CONN:=16}"
: "${REFSEQ_DIR:?}"
D=$B/sra/$r; mkdir -p $D $B/fastq $B/tmp
ok=0
for i in 1 2 3; do
  $TOOLS_BIN/aria2c -q -x $ARIA_CONN -s $ARIA_CONN -k 32M --file-allocation=none --auto-file-renaming=false \
     --allow-overwrite=true -d $D -o $r.sra "https://sra-pub-run-odp.s3.amazonaws.com/sra/$r/$r" && { ok=1; break; }
  sleep 15
done
[ $ok = 1 ] || { echo "download failed: $r" >&2; exit 1; }
mkdir -p $B/dl && date +%s > $B/dl/$r
for f in $REFSEQ_DIR/*; do ln -sf $f $D/; done
rm -f $B/fastq/${r}_*.fastq $B/fastq/$r.fastq
$TOOLS_BIN/fasterq-dump -q -e $FASTERQ_THREADS --split-3 --skip-technical \
   --seq-defline '@$si' --qual-defline '+' -O $B/fastq -t $B/tmp $D/$r.sra || { echo "fasterq-dump failed: $r" >&2; exit 1; }
rm -f $B/fastq/$r.fastq   # unpaired leftovers (mates trimmed away entirely); the screen uses read pairs
[ -s $B/fastq/${r}_2.fastq ] && rm -rf $D
