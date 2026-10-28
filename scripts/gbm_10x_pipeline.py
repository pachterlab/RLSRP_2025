"""Upstream long-running steps for manuscript Fig. 3 (10x Genomics 3' v3 glioblastoma): download, kb count,
vk denovo, vk ref, vk count. GBM-only port of varseek-examples/trash/celltype_pipeline.py (identical parameters;
the same code is in notebooks/Fig2_gbm_denovo.ipynb). Each step is skipped if its output exists.

These were run once on 2026-08-11 (env varseek_fresh, varseek 0.2.0, kallisto 0.52.0 via kb_python, STAR 2.7.10b,
32 threads; logs varseek-examples/logs/{gbm_prep,gbm_standard,gbm_denovo,gbm_ref,gbm_count}.log) and are NOT re-run
by figures/fig3_gbm_10x_cnv.py. Wall time on an 88-core machine: standard ~8 min, denovo ~32 min (STAR genome
generation adds ~1 h and ~30 GB if --star-index is empty), ref ~7 min, count ~7 min.

    python scripts/gbm_10x_pipeline.py download    # 19 GB FASTQ tar + Cell Ranger filtered matrix -> on-list
    python scripts/gbm_10x_pipeline.py reference   # Ensembl GRCh38 r114 DNA + GTF (gget), kb ref standard index
    python scripts/gbm_10x_pipeline.py standard    # kb count -x 10XV3 (gene expression, for labels)
    python scripts/gbm_10x_pipeline.py denovo      # vk denovo (STAR) -> variants/variants.tsv (523,105 calls)
    python scripts/gbm_10x_pipeline.py ref         # vk ref w=40 k=41 -> vk_ref_out/vcrs_index_denovo.idx
    python scripts/gbm_10x_pipeline.py count       # vk count -> vk_count_out/adata_cleaned.h5ad (5,604 x 232,041)
then
    python scripts/gbm_10x_labels.py               # labels (seconds)
    python figures/fig3_gbm_10x_cnv.py --recompute # tables + figure (seconds)

Paths: --base (default data/gbm_10x) and --reference-dir (default data/reference). The original run used
/home/jrich/Desktop/varseek-examples/data/{gbm_10x,reference} (data/gbm_10x in this repo is a symlink to it).
"""
import argparse
import glob
import os
import subprocess
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
URL = "https://cf.10xgenomics.com/samples/cell-exp/4.0.0/Parent_SC3v3_Human_Glioblastoma/Parent_SC3v3_Human_Glioblastoma"
TECHNOLOGY, READ_LENGTH = "10XV3", 91
W, K = 40, 41                       # w == k - 1
MIN_COUNTS_DENOVO, MIN_VAF = 5, 0.05
MIN_MAPQ = MIN_BASEQ = 20
MIN_COUNTS_CLEAN = 1                # vk clean per-cell-entry threshold
THREADS = 32


class P:
    def __init__(self, base, refdir, star_index):
        self.base, self.refdir = base, refdir
        e = os.path.join(refdir, "ensembl_grch38_release114")
        self.sequences = os.path.join(e, "Homo_sapiens.GRCh38.dna.primary_assembly.fa")
        self.gtf = os.path.join(e, "Homo_sapiens.GRCh38.114.gtf")
        s = os.path.join(refdir, "kb_standard_grch38")
        self.std_index, self.std_t2g, self.std_cdna = (os.path.join(s, x) for x in ("index.idx", "t2g.txt", "cdna.fa"))
        self.star_index = star_index or os.path.join(refdir, "star_index")  # sjdbOverhang 90 = 91 bp R2 - 1
        self.matrix = os.path.join(base, "filtered_feature_bc_matrix.h5")
        self.tar = os.path.join(base, "gbm_fastqs.tar")
        self.fastqs = os.path.join(base, "fastqs")
        self.whitelist = os.path.join(base, "whitelist_cells.txt")
        self.kb_out = os.path.join(base, "kb_standard_out")
        self.variants_dir = os.path.join(base, "variants")
        self.variants = os.path.join(self.variants_dir, "variants.tsv")
        self.vk_ref_out = os.path.join(base, "vk_ref_out")
        self.vcrs_index = os.path.join(self.vk_ref_out, "vcrs_index_denovo.idx")
        self.vcrs_t2g = os.path.join(self.vk_ref_out, "vcrs_t2g_denovo.txt")
        self.vk_count_out = os.path.join(base, "vk_count_out")

    def runs(self):  # (R1, R2) per lane; I1 not used by 10XV3
        r1s = sorted(glob.glob(os.path.join(self.fastqs, "**", "*_R1_*.fastq.gz"), recursive=True))
        return [(r1, r1.replace("_R1_", "_R2_")) for r1 in r1s]

    def flat(self):
        return [f for run in self.runs() for f in run]


def download(p):
    os.makedirs(p.base, exist_ok=True)
    if not os.path.exists(p.matrix):
        subprocess.run(["curl", "-sL", f"{URL}_filtered_feature_bc_matrix.h5", "-o", p.matrix], check=True)
    if not glob.glob(os.path.join(p.fastqs, "**", "*.fastq.gz"), recursive=True):
        if not os.path.exists(p.tar):
            subprocess.run(["curl", "-L", "-C", "-", f"{URL}_fastqs.tar", "-o", p.tar], check=True)
        os.makedirs(p.fastqs, exist_ok=True)
        subprocess.run(["tar", "-xf", p.tar, "-C", p.fastqs], check=True)
    if not os.path.exists(p.whitelist):  # Cell Ranger cells, without the "-1" suffix kallisto omits
        import scanpy as sc
        bcs = sc.read_10x_h5(p.matrix).obs_names
        with open(p.whitelist, "w") as f:
            f.writelines(f"{b.split('-')[0]}\n" for b in bcs)
    print(f"{len(p.runs())} lanes; on-list {sum(1 for _ in open(p.whitelist))} barcodes")


def reference(p):
    for path, what in [(p.sequences, "dna"), (p.gtf, "gtf")]:
        if not os.path.exists(path):
            d = os.path.dirname(path)
            subprocess.run(["gget", "ref", "-w", what, "-r", "114", "--out_dir", d, "-d", "human"], check=True)
            subprocess.run(["gunzip", path + ".gz"], check=True)
    if not os.path.exists(p.std_index):
        os.makedirs(os.path.dirname(p.std_index), exist_ok=True)
        subprocess.run(["kb", "ref", "-i", p.std_index, "-g", p.std_t2g, "-f1", p.std_cdna, "--workflow", "standard",
                        "-t", str(THREADS), p.sequences, p.gtf], check=True)


def standard(p):
    if os.path.exists(os.path.join(p.kb_out, "counts_unfiltered", "adata.h5ad")):
        return print("kb count already done")
    subprocess.run(["kb", "count", "-t", str(THREADS), "-i", p.std_index, "-g", p.std_t2g, "-x", TECHNOLOGY,
                    "-w", p.whitelist, "-o", p.kb_out, "--h5ad", "--overwrite"] + p.flat(), check=True)


def denovo(p):
    import varseek as vk
    if os.path.exists(p.variants):
        return print("variants already called")
    os.makedirs(p.variants_dir, exist_ok=True)
    vk.denovo(inputs=[r[-1] for r in p.runs()], sequences=p.sequences, gtf=p.gtf, aligner="STAR",
              star_genome_index_dir=p.star_index,
              star_alignment_prefix=os.path.join(p.variants_dir, "star_alignments", "star_"),
              out_bam_dir=os.path.join(p.variants_dir, "bams"), output=os.path.join(p.variants_dir, "variants.vcf.gz"),
              output_tsv=p.variants, min_counts=MIN_COUNTS_DENOVO, min_vaf=MIN_VAF, min_mapq=MIN_MAPQ,
              min_baseq=MIN_BASEQ, threads=THREADS, read_length=READ_LENGTH, verbose=1, technology=TECHNOLOGY,
              disable_baq=True)


def ref(p):
    import varseek as vk
    if os.path.exists(p.vcrs_index):
        return print("vcrs index already built")
    vk.ref(variants=p.variants, sequences=p.sequences, seq_id_column="seq_id", var_column="variant", out=p.vk_ref_out,
           reference_out_dir=p.refdir, save_variants_updated_dataframe=True, index_out=p.vcrs_index,
           vcrs_t2g_out=p.vcrs_t2g, gtf=p.gtf, w=W, k=K, species="human", threads=THREADS)


def count(p):
    import varseek as vk
    if os.path.exists(os.path.join(p.vk_count_out, "adata_cleaned.h5ad")):
        return print("vk count already done")
    # runs: kb count -k 41 -x 10XV3 --strand unstranded --num --mm --union -w <on-list>, then vk clean
    vk.count(p.flat(), index=p.vcrs_index, t2g=p.vcrs_t2g, technology=TECHNOLOGY, out=p.vk_count_out, k=K,
             threads=THREADS, strand="unstranded", min_counts=MIN_COUNTS_CLEAN, w=p.whitelist, sort_fastqs=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["download", "reference", "standard", "denovo", "ref", "count"])
    ap.add_argument("--base", default=os.path.join(REPO, "data", "gbm_10x"))
    ap.add_argument("--reference-dir", default=os.path.join(REPO, "data", "reference"))
    ap.add_argument("--star-index", default=None)
    a = ap.parse_args()
    os.environ["PATH"] = os.path.dirname(sys.executable) + os.pathsep + os.environ.get("PATH", "")  # use this env's kb
    p = P(a.base, a.reference_dir, a.star_index)
    globals()[a.step](p)
    print(f"gbm {a.step} DONE")


if __name__ == "__main__":
    main()
