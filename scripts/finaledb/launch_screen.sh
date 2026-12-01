#!/usr/bin/env bash
# Launch the FinaleDB screen with the settings used for the manuscript (see README.md, "Setup").
# usage: launch_screen.sh ROOT [START_BATCH]
#   env (optional): GPUKALLISTO (path to the patched gpukallisto binary), CONDA_ENV (default varseek)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
R=${1:?usage: launch_screen.sh ROOT [START_BATCH]}
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "${CONDA_ENV:-varseek}"
export REF_INDEX=$R/vk_ref_cmc104_k31_w27/vcrs_index.idx REF_T2G=$R/vk_ref_cmc104_k31_w27/vcrs_t2g.txt K=31
export KALLISTO=${GPUKALLISTO:?set GPUKALLISTO to the gpukallisto binary built with gpukallisto.patch} VK_THREADS=32
export FETCH_JOBS=4 ARIA_CONN=16 FASTERQ_THREADS=16 REFSEQ_DIR=$R/sra_refseq
bash "$HERE/run_finaledb_screen.sh" "$R" "${2:-0}" 2>&1 | tee -a "$R/screen.log"
