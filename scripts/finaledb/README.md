# varseek screen of FinaleDB cell-free DNA against COSMIC (GPU kallisto)

Genotypes every FinaleDB cfDNA whole-genome run whose raw reads are publicly downloadable against the full
COSMIC Cancer Mutation Census, using GPU kallisto (`gpukallisto`) for pseudoalignment.

## Cohort

FinaleDB (Zheng et al. 2021) holds 2,579 paired-end cfDNA WGS runs but stores only fragment coordinates;
the reads are in the source repositories. `01_cohort.py` queries every FinaleDB run and the NCBI SDL access
status of every SRA accession:

| Study | Runs | Raw reads |
|---|---|---|
| Adalsteinsson et al. 2017 | 1,508 | dbGaP-controlled (phs001417) |
| Cristiano et al. 2019 | 540 | EGA (no SRA accession) |
| Jiang et al. 2015 | 225 | EGA |
| Burnham et al. 2018 | 141 | dbGaP-controlled (phs001564) |
| Rabinowitz et al. 2019 | 74 | dbGaP-controlled (phs001650) |
| Sun et al. 2019 | 31 | EGA |
| **Snyder et al. 2016 (GSE71378)** | **60** | **public SRA** |

The screen therefore covers the 60 Snyder et al. runs: 12.4 billion read pairs (1.54 Tb) from 48 patients
with cancer (16 types; lung 9, pancreatic 8, breast 6), 4 healthy individuals (BH01, IH01-IH03), and 8 patients with inflammatory bowel disease or systemic lupus erythematosus. Depth ranges
from ~1x to ~100x.

## Reference (`02_build_reference.py`)

COSMIC CMC **v104** GRCh38 genome VCRSs, **k = 31, w = 27**, `shorten_repetitive_regions`, removal of VCRSs
sharing a 31-mer with the GRCh38 primary assembly (bowtie2), no kallisto D-list: 5,627,920 VCRSs,
132 M 31-mers, 0.83 GB index, built in 24 min with 32 threads. The build is the manuscript's NA12878 genome reference recipe with two
deviations:
- **k = 31 instead of 51.** Most Snyder runs are single-stranded libraries with adapter-trimmed mates of
  35-45 bp (SRA avgLength 69-86 per spot), which cannot contain a 51-mer. With k = 31, every read of
  length >= 31 that covers a variant contains a variant-spanning k-mer.
- **CMC v104 instead of v101.** COSMIC's download API no longer serves v101.

32 VCRSs are COSMIC insertions whose inserted sequence is the Illumina TruSeq adapter
(`AGATCGGAAGAGC...`); reads with adapter read-through match them. They are excluded from all analyses
(`adapter_vcrs.txt`).

## GPU kallisto

`vk count` passes `--union` to `kallisto bus` by default. gpukallisto did not implement `--union` and
silently fell back to CPU kallisto. The screen's binary was built from the `gpu` branch of
pachterlab/kallisto at commit `2a74435` plus `gpukallisto.patch`. The patch is the source of that build (commit
`d446d8c`, [pachterlab/kallisto#515](https://github.com/pachterlab/kallisto/pull/515)), with `GPU.md` updated to list
`--union`. Along with `--union`, it adds 128-bit k-mers, `-B` batch files, plain-FASTQ reading and build fixes. For `--union`, the transcript set of each read is the union of the transcript sets of its k-mer ECs (as in CPU
`MinCollector::unionECs`), computed by `compute_union_sizes_kernel` + `union_transcripts_kernel`
(concatenate, in-place heapsort, dedup); unseen sets go through the existing new-EC handler.
`gpukallisto quant --union` still falls back to CPU (only `bus` was changed).

Parity on batch 1 (2 runs, 152.5 M mate reads; `04_gpu_cpu_parity.sh`, which writes `parity_b1/parity.json` and
`warm_benchmark.json`): 1,689,710 reads pseudoaligned by
both; 1,689,709 identical ECs; 18,842 / 18,844 run x VCRS entries identical. The one differing read (39 bp)
shares a 31-mer with all three VCRSs in its GPU union; CPU kallisto reports one, because its k-mer walk
skips k-mers along a unitig. With a warm page cache, the GPU pipeline processes the 152.5 M reads in 3.5 s
(~43 M reads/s, ~6 host cores) vs ~15 s for CPU kallisto at 32 threads, plus ~9 s of index setup for either.
In the screen, genotyping is bound by reading uncompressed FASTQ from disk (~1 GB/s).

## Setup

Software used for the manuscript run (`results/system_info.txt`): varseek 0.2.1, kb_python 0.31.0, sra-tools
3.4.1, aria2 1.37.0, bowtie2, Python with pandas, pyarrow, scipy and matplotlib (Liberation Sans font for the
figure), and an NVIDIA RTX 5090 (32 GB) with 32 CPU cores and 182 GB RAM. The screen needs about 2 TB of free disk
for two batches of uncompressed FASTQ.

```bash
# varseek and the download tools
pip install varseek==0.2.1 kb_python==0.31.0
conda install -c bioconda -c conda-forge sra-tools=3.4.1 aria2=1.37.0 bowtie2

# gpukallisto (CUDA toolkit, nvcomp, CMake >= 3.23; see GPU.md in the patched tree)
git clone -b gpu-varseek https://github.com/josephrich98/kallisto.git && cd kallisto   # PR #515 (d446d8c)
#   equivalently: pachterlab/kallisto at 2a74435 + `git apply scripts/finaledb/gpukallisto.patch`
mkdir build && cd build && cmake .. && make      # -> build/src/gpukallisto and build/src/kallisto (CPU)

# inputs under ROOT
gget ref -w dna,gtf -r 114 -d --out_dir ROOT/reference/ensembl_grch38_release114 human && gunzip ROOT/reference/ensembl_grch38_release114/*.gz
#   COSMIC CMC v104 (licensed): CancerMutationCensus_AllData_v104_GRCh37.tsv from cancer.sanger.ac.uk -> ROOT/cosmic/
#   (the file also has the GRCh38 positions that 00_cmc_to_hgvs.py uses)
#   hs37d5 refseq objects for the reference-compressed Snyder .sra files: `prefetch SRR2130005`, then copy every
#   file in its directory except the .sra into ROOT/sra_refseq/
```

## Run

```bash
python 00_cmc_to_hgvs.py ROOT/cosmic/CancerMutationCensus_AllData_v104_GRCh37.tsv ROOT/cosmic/CMC_v104_GRCh38_seq_id_variant.tsv
python 01_cohort.py ROOT                     # cohort.tsv (60 runs, 16 batches); queries FinaleDB, NCBI SDL and ENA
python 02_build_reference.py ROOT 32         # vk_ref_cmc104_k31_w27/ (needs bowtie2)
python adapter_vcrs.py ROOT                  # adapter_vcrs.txt (32 VCRSs)
python 03_cmc_annotation.py ROOT/cosmic/CancerMutationCensus_AllData_v104_GRCh37.tsv ROOT/cosmic/CMC_v104_GRCh38_seq_id_variant.tsv ROOT/cmc_v104_annotation.parquet
GPUKALLISTO=/path/to/kallisto/build/src/gpukallisto bash launch_screen.sh ROOT     # results/ (resumable: launch_screen.sh ROOT START_BATCH)
# optional GPU/CPU parity and warm-cache benchmark on batch 1; needs batch 1's FASTQs (see the header of 04_gpu_cpu_parity.sh)
REF_INDEX=ROOT/vk_ref_cmc104_k31_w27/vcrs_index.idx REF_T2G=ROOT/vk_ref_cmc104_k31_w27/vcrs_t2g.txt K=31 \
  KALLISTO=/path/to/kallisto/build/src/gpukallisto bash 04_gpu_cpu_parity.sh ROOT 1
python 05_analyze.py ROOT                    # analysis/{samples.tsv,calibration.tsv,association.parquet,hotspot_calls.tsv,summary.json}
python 06_figure.py ROOT OUT_PREFIX          # OUT_PREFIX.pdf/.png = manuscript Figures/finaledb_cosmic_screen.pdf
```

05 and 06 need only `cohort.tsv`, `cmc_v104_annotation.parquet`, `adapter_vcrs.txt`, `vk_ref_*/vcrs_t2g.txt`,
`results/b*.counts.parquet`, `results/b*.run_info.txt` and `results/timing.tsv`, and they finish in under a
minute. Run on the outputs of the manuscript screen, they reproduce `summary.json` and the figure exactly.

### Where the manuscript numbers come from

| Manuscript value | Source |
|---|---|
| 2,579 FinaleDB runs, 60 public | `01_cohort.py` output, `finaledb_runs_access.tsv` |
| 12.4 B read pairs, 1.54 Tb, groups, depths | `analysis/summary.json` (`read_pairs`, `bases`), `analysis/samples.tsv` |
| 5.63 M VCRSs, 0.83 GB index, 24 min build | `vk_ref_cmc104_k31_w27/vcrs_t2g.txt`, `vcrs_index.idx` size, `build_time.json` |
| 22.3 B mate reads in 1.1 h (16 batches) | `summary.json`: `reads_processed_by_kallisto`, `seconds.vk_count` |
| deepest run: 3.1 B reads, 12 min, 4.1 GB | `summary.json`: `deepest_run` (from `results/b0.run_info.txt`) |
| 5.0 h end to end | `summary.json`: `end_to_end_seconds` |
| 1,427 hotspots, 236 genes, 708 tests, FWER 0.015, KRAS 3/8 vs 0.02, P = 5.5e-4 | `summary.json`: `hotspot_scan`; calls in `analysis/hotspot_calls.tsv` |
| calibration r = 0.998, slope 1.00, median relative error 4.8% | `summary.json`: `calibration` |

`run_finaledb_screen.sh` follows the varseek-examples `sra_screens/common/run_screen.sh`: runs are multiplexed through `vk count -x SMARTSEQ2`
and per-run, per-mate counts are read from the raw BUS file. Downloads use aria2c against the NCBI public S3
mirror (16 connections, ~100 MB/s); the runs are reference-compressed against hs37d5, so the refseq objects
fetched once by `prefetch` are linked next to each `.sra`. Batch b+1 is prepared during genotyping of batch b
when its FASTQ footprint fits on disk.

The 16 `vk count` batches processed 22.3 billion mate reads in 3,819 seconds summed across batches. The
end-to-end elapsed time from the first batch download to the final extraction was 17,845 seconds (5.0 hours).
The `total_from_batch_0` row in `results/timing.tsv` starts after the initial batch is prepared and therefore
omits 3,932 seconds of download, conversion, and setup; it is not the end-to-end runtime. Preparation and
genotyping can overlap, so stage durations should not be added or subtracted to infer I/O time.

## Analysis (`05_analyze.py`)

- **Throughput (panel a).** Batch `vk count` wall times are plotted against the matching processed-read
  counts from `results/b*.run_info.txt`. The reference line uses aggregate throughput across all batches,
  not a regression or a measured projection beyond the 60 public runs.
- **Calibration (panel d).** Germline variants act as an internal truth set. Per sample, read counts at
  near-fixed autosomal SNVs (gnomAD AF >= 0.95) are fit with a zero-inflated negative binomial
  (mean = depth x dosage, Hardy-Weinberg dosage at the variant's AF;
  locus detectability pi shared, estimated on samples with depth >= 20 reads/locus). The fit then predicts,
  with no further parameters, the detection probability of every variant at AF < 0.95 at the sample's call
  threshold m_s = max(1, ceil(0.1 mu_s)) reads. Calibration is scored on held-out AF bins >= 0.01.
- **BH01 is one individual.** A pooled-plasma dosage model (dosage = AF) predicts 0.65 detection at AF 0.1-0.2
  in BH01; observed is 0.26, the same as the individual IH01 at equal depth, so all runs are modeled as individuals.
- **Error floor.** The fraction of gnomAD-absent catalog SNVs reaching the threshold. It is an upper bound on
  the per-variant false-positive rate: it exceeds the observed rate at AF < 1e-4 variants.
- **Driver-hotspot association (panel c).** A genome-wide, variant-level scan is not informative here (6-9 runs
  per cancer type, mostly < 1x; a germline-expectation null is confounded by library type/depth and by common
  SNPs, e.g. EGFR p.Q787=, that lack gnomAD values in CMC; an earlier version of this scan produced spurious
  Bonferroni hits such as a LAMA5 variant carried by 35/60 runs including all 4 healthy individuals). The scan
  is therefore pre-specified: 1,427 recurrent (COSMIC count >= 20), non-synonymous, gnomAD-absent hotspots in 236
  CGC tier-1 genes. A call needs >= 2 supporting fragments (max over mates) and the depth-aware threshold;
  variants called in any of the 12 non-cancer runs are removed (panel of normals). Per run, the null call rate is
  the run's call rate over all ~4 M filtered gnomAD-absent catalog variants; per gene, P(carrier) =
  1 - (1 - e_s)^n_gene, recalibrated on the runs outside the tested cancer type; exact Poisson-binomial test,
  Bonferroni over 236 genes x 3 cancer types. Depth/library-stratified label permutations give a family-wise
  error of 0.015. Result: one hit, KRAS in pancreatic cancer (3/8 runs: G12R in IC52, G12V in IC21 and IC47;
  0.02 expected; Bonferroni P = 5.5e-4). Fragments may include PCR duplicates (no positions in the BUS output).
