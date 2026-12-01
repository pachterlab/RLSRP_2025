#!/usr/bin/env bash
# GPU vs CPU kallisto on the same batch: identical vk count call (SMARTSEQ2 multiplexing, 32 threads),
# once with --kallisto <gpukallisto> and once with kb's bundled CPU kallisto 0.52.0. Records wall time
# and peak memory and compares the per-run, per-VCRS counts extracted from each raw BUS file (parity.json).
# Then runs `kallisto bus` directly (no kb/vk wrapper) with a warm page cache, once with gpukallisto and
# once with the CPU kallisto from the same build, and compares the transcript set of every read
# (ROOT/warm_benchmark.json, via warm_benchmark.py). Manuscript run: batch 1.
# The batch's FASTQs must be present: run_finaledb_screen.sh deletes them after genotyping, so run this
# after `prep` of the batch and before its `count` (or prepare the batch again).
# usage: 04_gpu_cpu_parity.sh ROOT BATCH       env: REF_INDEX REF_T2G K KALLISTO [KALLISTO_CPU]
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$1; b=$2; B=$ROOT/work/b$b; P=$ROOT/parity_b$b; mkdir -p $P
ls $B/fastq/*_1.fastq | sed 's/_1.fastq$//' | while read p; do echo ${p}_1.fastq ${p}_2.fastq; done > $P/fastq_list.txt
cat $(cat $P/fastq_list.txt) > /dev/null   # warm the page cache so neither run pays first-read I/O
for mode in gpu cpu; do
  [ -s $P/$mode.counts.parquet ] && continue
  rm -rf $P/$mode
  KARG=(); [ $mode = gpu ] && KARG=(--kallisto $KALLISTO)
  /usr/bin/time -v vk count -i $REF_INDEX -g $REF_T2G -x SMARTSEQ2 -k $K -t 32 "${KARG[@]}" \
      --disable_clean -o $P/$mode $(cat $P/fastq_list.txt) > $P/$mode.log 2>&1
  python $HERE/extract_from_bus.py $P/$mode/kb_count_out_vcrs $P/fastq_list.txt $P/$mode.counts.parquet >> $P/$mode.log 2>&1
  grep -E "Elapsed|Maximum resident" $P/$mode.log
done
python - "$P" <<'EOF'
import sys, json, re, pandas as pd
P = sys.argv[1]
g, c = (pd.read_parquet(f"{P}/{m}.counts.parquet") for m in ("gpu", "cpu"))
key = ["run_accession", "variant"]
m = g.merge(c, on=key, how="outer", suffixes=("_gpu", "_cpu")).fillna(0)
same = (m.reads_gpu == m.reads_cpu)
res = {"entries_union": len(m), "entries_identical_reads": int(same.sum()),
       "frac_identical": float(same.mean()),
       "total_reads_gpu": int(m.reads_gpu.sum()), "total_reads_cpu": int(m.reads_cpu.sum()),
       "pearson_r_reads": float(m.reads_gpu.corr(m.reads_cpu)),
       "only_gpu": int(((m.reads_gpu > 0) & (m.reads_cpu == 0)).sum()),
       "only_cpu": int(((m.reads_cpu > 0) & (m.reads_gpu == 0)).sum())}
for mode in ("gpu", "cpu"):
    log = open(f"{P}/{mode}.log").read()
    t = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", log).group(1).split(":")
    res[f"wall_s_{mode}"] = sum(float(x) * 60 ** i for i, x in enumerate(reversed(t)))
    res[f"maxrss_gb_{mode}"] = int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", log).group(1)) / 1e6
    ri = json.load(open(f"{P}/{mode}/kb_count_out_vcrs/run_info.json"))
    res[f"n_processed_{mode}"], res[f"n_pseudoaligned_{mode}"] = ri["n_processed"], ri["n_pseudoaligned"]
json.dump(res, open(f"{P}/parity.json", "w"), indent=1)
print(json.dumps(res, indent=1))
EOF

# ---- direct kallisto bus, warm page cache: GPU pipeline timing and per-read transcript-set parity ----
KALLISTO_CPU=${KALLISTO_CPU:-$(dirname $KALLISTO)/kallisto}   # CPU kallisto from the same build
FQ=$(cat $P/fastq_list.txt)
cat $FQ > /dev/null; cat $FQ > /dev/null
for mode in gpu cpu; do
  T=$P/warm_$mode; rm -rf $T; mkdir -p $T
  BIN=$KALLISTO; [ $mode = cpu ] && BIN=$KALLISTO_CPU
  /usr/bin/time -f "WALL %e RSS %M CPU %P" $BIN bus -i $REF_INDEX -o $T -x BULK -t 32 --num --union $FQ > $P/warm_$mode.log 2>&1
  grep -E "WALL|Pipeline wall|Total Setup" $P/warm_$mode.log
done
python $HERE/warm_benchmark.py $P $ROOT/warm_benchmark.json
