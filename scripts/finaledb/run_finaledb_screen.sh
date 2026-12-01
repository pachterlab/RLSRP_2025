#!/usr/bin/env bash
# FinaleDB public cfDNA WGS screen: download -> FASTQ -> multiplexed vk count (GPU kallisto) -> per-run table.
# Adapted from varseek-examples/sra_screens/common/run_screen.sh (same batching, BUS extraction and timing logs) with:
#   - prefetch --max-size 300G (the deepest Snyder runs exceed 100 GB of .sra),
#   - a disk guard: batch b+1 is downloaded/converted while batch b is genotyped only if its
#     estimated FASTQ + .sra footprint fits in the free space; otherwise it is prepared afterwards,
#   - raw BUS files are kept (results/b<b>.bus/) for re-analysis.
#
# usage: run_finaledb_screen.sh ROOT [START_BATCH]
#   env: REF_INDEX REF_T2G K KALLISTO VK_THREADS PREFETCH_STREAMS FASTERQ_JOBS FASTERQ_THREADS TOOLS_BIN
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
: "${REF_INDEX:?}"; : "${REF_T2G:?}"; : "${K:=51}"; : "${VK_THREADS:=32}"
: "${FETCH_JOBS:=4}"; : "${ARIA_CONN:=16}"; : "${FASTERQ_THREADS:=8}"
: "${TOOLS_BIN:=$HOME/miniconda3/envs/vk_tools/bin}"; : "${REFSEQ_DIR:?directory with the hs37d5 refseq objects}"
export PATH="$PATH:$TOOLS_BIN"   # prefetch / fasterq-dump; appended so the varseek env keeps priority
ROOT=${1:?usage: run_finaledb_screen.sh ROOT [START_BATCH]}; START=${2:-0}
W=$ROOT/work; mkdir -p $W $ROOT/results
NB=$(python -c "import pandas as pd; print(pd.read_csv('$ROOT/cohort.tsv',sep='\t').batch.max()+1)")
TIMING=$ROOT/results/timing.tsv
[ -f $TIMING ] || echo -e "batch\tstage\tstart\tend\tseconds" > $TIMING
log_t(){ echo -e "$1\t$2\t$3\t$4\t$(( $4 - $3 ))" >> $TIMING; }
KARG=(); [ -n "${KALLISTO:-}" ] && KARG=(--kallisto "$KALLISTO")
KBIN=${KALLISTO:-kallisto}

{ echo "date: $(date)"; echo "host: $(hostname)"; echo "cpus: $(nproc)"; free -g | head -2
  command -v nvidia-smi >/dev/null && nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv
  echo "varseek: $(python -c 'import varseek;print(varseek.__version__)')"
  echo "kb_python: $(python -c 'import importlib.metadata as m;print(m.version("kb_python"))')"
  echo "kallisto: $KBIN ($($KBIN version 2>/dev/null | head -1))"
  echo "sra-tools: $(prefetch --version 2>&1 | grep -o '[0-9.]*' | head -1)"
  echo "aria2c: $($TOOLS_BIN/aria2c --version | head -1)"
  echo "VK_THREADS=$VK_THREADS FETCH_JOBS=$FETCH_JOBS ARIA_CONN=$ARIA_CONN FASTERQ_THREADS=$FASTERQ_THREADS"
  echo "REF_INDEX=$REF_INDEX"; } > $ROOT/results/system_info.txt 2>&1

# estimated bytes on disk for batch $1: .sra (~0.45 B/base) + uncompressed FASTQ (~2.6 B/base) + fasterq tmp margin
need_bytes(){ python -c "import pandas as pd; d=pd.read_csv('$ROOT/cohort.tsv',sep='\t'); print(int(d[d.batch==$1].base_count.sum()*3.6))"; }
free_bytes(){ df --output=avail -B1 $W | tail -1; }

fetch_convert(){  # $1 = batch dir, $2 = list of runs. Download (aria2c) and conversion are pipelined per run;
  B=$1            # the stage split in timing.tsv is: download = until the last .sra finished, fasterq = the rest
  export REFSEQ_DIR FASTERQ_THREADS TOOLS_BIN ARIA_CONN
  cat $2 | xargs -P $FETCH_JOBS -I{} bash $HERE/fetch_run.sh {} $B 2>> $B/fetch.err
  t1=$(cat $B/dl/* 2>/dev/null | sort -n | tail -1); [ -n "$t1" ] || t1=$(date +%s)
  echo $t1 > $B/.t1
}

prep(){  # download + convert batch $1 (resumable; failed runs retried once)
  b=$1; B=$W/b$b; mkdir -p $B/sra $B/fastq $B/tmp
  [ -f $B/prep.done ] && return 0
  python -c "import pandas as pd; d=pd.read_csv('$ROOT/cohort.tsv',sep='\t'); d[d.batch==$b].run_accession.to_csv('$B/runs.txt',index=False,header=False)"
  todo(){ while read r; do [ -s $B/fastq/${r}_2.fastq ] && [ ! -d $B/sra/$r ] || echo $r; done < $B/runs.txt; }
  todo > $B/todo.txt
  t0=$(date +%s); fetch_convert $B $B/todo.txt; t1=$(cat $B/.t1); t2=$(date +%s)
  todo > $B/retry.txt
  if [ -s $B/retry.txt ]; then rm -rf $(sed "s#^#$B/sra/#" $B/retry.txt); fetch_convert $B $B/retry.txt; t2=$(date +%s); fi
  log_t $b download $t0 $t1; log_t $b fasterq_dump $t1 $t2
  todo | sed "s/$/\tbatch$b/" >> $ROOT/results/failed_runs.txt
  du -sb $B/fastq | cut -f1 > $ROOT/results/b$b.fastq_bytes
  touch $B/prep.done
}

count(){  # genotype batch $1
  b=$1; B=$W/b$b
  [ -f $ROOT/results/b$b.counts.parquet ] && return 0
  ls $B/fastq/*_1.fastq | sed 's/_1.fastq$//' | while read p; do [ -s ${p}_2.fastq ] && echo ${p}_1.fastq ${p}_2.fastq; done > $B/fastq_list.txt
  nvidia-smi --query-gpu=timestamp,utilization.gpu,memory.used --format=csv,noheader -l 5 > $ROOT/results/b$b.gpu_util.csv 2>/dev/null & NV=$!
  t0=$(date +%s)
  /usr/bin/time -v vk count -i $REF_INDEX -g $REF_T2G -x SMARTSEQ2 -k $K -t $VK_THREADS "${KARG[@]}" \
     --disable_clean -o $B/vkout $(cat $B/fastq_list.txt) > $B/vk.log 2>&1
  t1=$(date +%s); log_t $b vk_count $t0 $t1; kill $NV 2>/dev/null
  if [ ! -s $B/vkout/kb_count_out_vcrs/output.bus ]; then  # vk count can exit 0 when kb count fails
    echo "VK_COUNT_FAILED batch $b (no output.bus); see $B/vk.log:"; grep -m5 -iE "error|abort" $B/vk.log; exit 1
  fi
  python $HERE/extract_from_bus.py $B/vkout/kb_count_out_vcrs $B/fastq_list.txt $ROOT/results/b$b.counts.parquet >> $B/vk.log 2>&1
  t2=$(date +%s); log_t $b extract $t1 $t2
  if [ -s $ROOT/results/b$b.counts.parquet ]; then
    KD=$B/vkout/kb_count_out_vcrs
    grep -E "n_processed|n_pseudoaligned|call" $KD/run_info.json > $ROOT/results/b$b.run_info.txt
    grep -E "Maximum resident|Elapsed|Percent of CPU" $B/vk.log >> $ROOT/results/b$b.run_info.txt
    grep -iE "gpu|GPU" $B/vk.log | head -20 > $ROOT/results/b$b.gpu_log.txt
    mkdir -p $ROOT/results/b$b.bus
    cp $KD/output.bus $KD/matrix.ec $KD/transcripts.txt $KD/matrix.sample.barcodes $KD/run_info.json $B/fastq_list.txt $ROOT/results/b$b.bus/ 2>/dev/null
    cp $B/vk.log $ROOT/results/b$b.vk.log
    rm -rf $B/fastq $B/tmp $B/vkout
  else
    echo "EXTRACT_FAILED batch $b; see $B/vk.log"; exit 1
  fi
}

T0=$(date +%s)
prep $START
for ((b=START; b<NB; b++)); do
  PP=""
  if (( b+1 < NB )); then
    if (( $(free_bytes) > $(need_bytes $((b+1))) + 150000000000 )); then prep $((b+1)) & PP=$!
    else echo "batch $((b+1)) prepared after batch $b (disk guard)"; fi
  fi
  count $b
  if (( b+1 < NB )); then if [ -n "$PP" ]; then wait $PP; else prep $((b+1)); fi; fi
  echo "batch $b done $(date)"
done
log_t all total_from_batch_$START $T0 $(date +%s)
echo SCREEN_FINISHED
