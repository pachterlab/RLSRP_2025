"""NA12878 (GIAB HG001) chromosome 20 benchmark: hap.py summary for main Fig. 2c and the source data for Supp. Fig. S11.

Outputs (tracked, small):
  figures/source_data/na12878/happy_all_tools_summary.csv
      TP/FP/FN/precision/recall/F1 per tool (SNP, INDEL, ALL) -- the NA12878 input to main Fig. 2c
      (figures/fig2_recall_precision.py) and the source of the paper's NA12878 numbers.
  figures/source_data/na12878/happy_<tool>.summary.csv
      the raw hap.py summary CSV of each tool.
  figures/source_data/na12878/happy_call_labels.tsv.gz
      one row per (tool, POS, REF, ALT) call that hap.py assessed in the GIAB confident regions, with its
      hap.py decision (BD = TP / FP) -- everything needed to redraw Supp. Fig. S11 without the VCFs.

Usage (from the repo root):
  python figures/na12878_benchmark.py                 # rebuild the tables from the existing hap.py outputs
  python figures/na12878_benchmark.py --rerun_happy   # re-run hap.py (podman, ~1 min/tool) into
                                                      #   data/na12878_happy_rerun/ and rebuild from those
  python figures/na12878_benchmark.py --check         # also assert the paper's NA12878 numbers

Inputs (--na12878_dir, default data/na12878_chr20; on the analysis machine this is a symlink to
varseek-examples/data/na12878_chr20, the working directory of notebooks/Fig2_Supp7_NA12878.ipynb):
  giab/truth_chr20_ens.vcf.gz, giab/confident_chr20_ens.bed       GIAB v4.2.1 HG001 truth, chr20, Ensembl names
  giab/truth_chr20_ens_cmc_only.vcf.gz                            truth intersect COSMIC CMC (488 records)
  varseek_count_out_seed_c2v10_k41_thr5_srr_pb_snpvaf25_indelvaf10/varseek_variants_normalized.vcf.gz
  varseek_count_out_cmc_k51_w45_utNone_srr1_dlist1_vaf25_ivaf0.1_thr5/varseek_variants_normalized.vcf.gz
  gatk_out/vcf_output/deepvariant_variants_nonref_normalized.vcf.gz
  gatk_out/vcfs/{haplotypecaller,mutect2}/*_output_filtered_applied_nonref_normalized.vcf.gz
  strelka_out/results/variants/variants_nonref_normalized.vcf.gz
  varscan_out/varscan_variants_with_contigs_nonref_normalized.vcf.gz
  (all produced by notebooks/Fig2_Supp7_NA12878.ipynb, normalized with bcftools norm -m -both -c w and
  restricted to chr20) and the existing hap.py outputs
  happy_output_seed_c2v10_k41_thr5_srr_pb_snpvaf25_indelvaf10/ (varseek, varseek COSMIC) and
  happy_output_per_tool/<tool>/ (the five callers).
  Reference: Ensembl GRCh38 release 114 primary assembly (--reference).

The final varseek configuration (the one in the paper) is run tag seed_c2v10_k41_thr5_srr_pb_snpvaf25_indelvaf10:
vk denovo min 2 reads / MAPQ 20 / BQ 20 / VAF 0.10; vk ref k=41 w=40 shorten_repetitive_regions;
vk count min_reads=5, pseudobam validation, VAF floors 0.25 (SNV) / 0.10 (indel).

Upstream long runs (documented, NOT re-run here; all in notebooks/Fig2_Supp7_NA12878.ipynb, run from the
varseek-examples repo root so that paths are data/na12878_chr20/...):
  1. reads: samtools view -b <GIAB RMNISTHS_30xdownsample.bam URL> 20 | samtools collate | samtools fastq
     -> reads/NA12878_chr20_R{1,2}.fastq.gz (6,633,667 pairs)
  2. truth: bcftools view -r chr20 | annotate --rename-chrs | norm -f ref -m -both (GIAB v4.2.1 HG001 GRCh38)
  3. samtools faidx ref 20 > chr20.fa; bowtie2-build chr20.fa chr20
  4. vk.denovo(aligner="bowtie2", variant_caller="bam2vcf", min_counts=2, min_mapq=20, min_baseq=20,
     min_vaf=0.10, technology="dna", parity="paired")  -> 131,042 candidates
  5. vk.ref(k=41, w=40, shorten_repetitive_regions=True, remove_alignment_to_reference=False) -> 127,993 VCRSs
  6. vk.count(technology="dna", parity="paired", min_reads=5, pseudobam_validation=True,
     reference_bam=<vk denovo bowtie2 BAM>, check_alignment_position=True, min_snp_vaf=0.25, min_indel_vaf=0.10)
  7. the five callers, all on the vk denovo bowtie2 BAM (scripts/run_*_for_benchmarking.py --dna ...; exact
     commands in the notebook cells "DeepVariant ..." through "VarScan2 ...")
  8. COSMIC genotyping track: vk.ref on CMC (GRCh38 coords), k=51 w=45, shorten_repetitive_regions, d-list vs
     GRCh38 (bowtie2); vk.count min_reads=5, VAF floors 0.25/0.10.
  9. hap.py (this script reproduces it with --rerun_happy, ~1 min/tool): podman run [--security-opt label=disable]
     mgibio/hap.py:v0.3.12 /opt/hap.py/bin/hap.py -r ref -f confident_chr20_ens.bed --location 20
     --engine=scmp-somatic -o <prefix> truth.vcf.gz query.vcf.gz
     Verified 2026-10-12: re-running hap.py gives byte-identical summaries and identical TP/FP call labels.
"""
import argparse
import gzip
import os
import subprocess
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import DATA_DIR, SOURCE_DATA_DIR  # noqa: E402

RUN_TAG = "seed_c2v10_k41_thr5_srr_pb_snpvaf25_indelvaf10"
COSMIC_TAG = "cmc_k51_w45_utNone_srr1_dlist1_vaf25_ivaf0.1_thr5"
OUT_DIR = os.path.join(SOURCE_DATA_DIR, "na12878")

# order and labels exactly as in notebooks/Fig2_Supp7_NA12878.ipynb (TOOL_ORDER / TOOL_DISPLAY_NAMES)
TOOL_LABELS = {
    "varseek": "varseek_denovo",
    "varseek_cosmic": "varseek_genotyping (cosmic)",
    "haplotypecaller": "gatk_haplotypecaller",
    "mutect2": "gatk_mutect2",
    "strelka2": "strelka2",
    "varscan": "varscan",
    "deepvariant": "deepvariant",
}
UPSET_TOOLS = ["varseek", "haplotypecaller", "mutect2", "strelka2", "varscan", "deepvariant"]

# paper numbers (main.tex Results), ALL = SNP + INDEL pooled: (recall %, precision %)
PAPER = {"varseek": (95.4, 98.8), "haplotypecaller": (97.7, 98.6), "deepvariant": (97.1, 99.8),
         "strelka2": (94.4, 99.7), "varscan": (93.6, 96.7), "mutect2": (80.2, 99.3), "varseek_cosmic": (92.9, 99.6)}


def tool_inputs(root):
    """tool -> (truth vcf, query vcf, existing hap.py prefix)."""
    truth = os.path.join(root, "giab", "truth_chr20_ens.vcf.gz")
    happy_run = os.path.join(root, f"happy_output_{RUN_TAG}")
    per_tool = os.path.join(root, "happy_output_per_tool")
    return {
        "varseek": (truth, os.path.join(root, f"varseek_count_out_{RUN_TAG}", "varseek_variants_normalized.vcf.gz"),
                    os.path.join(happy_run, "varseek_vs_giab_truth")),
        "varseek_cosmic": (os.path.join(root, "giab", "truth_chr20_ens_cmc_only.vcf.gz"),
                           os.path.join(root, f"varseek_count_out_{COSMIC_TAG}", "varseek_variants_normalized.vcf.gz"),
                           os.path.join(happy_run, f"varseek_{COSMIC_TAG}_vs_giab_truth")),
        "haplotypecaller": (truth, os.path.join(root, "gatk_out", "vcfs", "haplotypecaller",
                                                "haplotypecaller_output_filtered_applied_nonref_normalized.vcf.gz"),
                            os.path.join(per_tool, "haplotypecaller", "haplotypecaller_vs_giab_truth")),
        "mutect2": (truth, os.path.join(root, "gatk_out", "vcfs", "mutect2",
                                        "mutect2_output_filtered_applied_nonref_normalized.vcf.gz"),
                    os.path.join(per_tool, "mutect2", "mutect2_vs_giab_truth")),
        "strelka2": (truth, os.path.join(root, "strelka_out", "results", "variants", "variants_nonref_normalized.vcf.gz"),
                     os.path.join(per_tool, "strelka2", "strelka2_vs_giab_truth")),
        "varscan": (truth, os.path.join(root, "varscan_out", "varscan_variants_with_contigs_nonref_normalized.vcf.gz"),
                    os.path.join(per_tool, "varscan", "varscan_vs_giab_truth")),
        "deepvariant": (truth, os.path.join(root, "gatk_out", "vcf_output", "deepvariant_variants_nonref_normalized.vcf.gz"),
                        os.path.join(per_tool, "deepvariant", "deepvariant_vs_giab_truth")),
    }


def run_happy(truth, query, prefix, reference, bed, threads):
    os.makedirs(os.path.dirname(prefix), exist_ok=True)
    mounts = sorted({os.path.dirname(p) for p in (truth, query, prefix, reference, bed)})
    # label=disable: on this SELinux host the container's libc otherwise fails to load ("cannot change memory
    # protections"); it does not affect hap.py's behaviour.
    cmd = (["podman", "run", "--rm", "--security-opt", "label=disable"] + [a for d in mounts for a in ("-v", f"{d}:{d}")]
           + ["mgibio/hap.py:v0.3.12", "/opt/hap.py/bin/hap.py", "-r", reference, "-f", bed, "--location", "20",
              "--threads", str(threads), "--engine=scmp-somatic", "-o", prefix, truth, query])
    print(" ".join(cmd), flush=True)
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)


def confusion_rows(tool, summary_csv):
    """Same arithmetic as the notebook's happy_confusion_counts + summary table."""
    s = pd.read_csv(summary_csv)
    s = s[s["Filter"] == "PASS"].set_index("Type")
    cms = {t: (int(s.loc[t, "TRUTH.TP"]), int(s.loc[t, "QUERY.FP"]), int(s.loc[t, "TRUTH.FN"])) for t in ("SNP", "INDEL")}
    cms["ALL"] = tuple(sum(v) for v in zip(cms["SNP"], cms["INDEL"]))
    rows = []
    for typ, (tp, fp, fn) in cms.items():
        prec = tp / (tp + fp) if tp + fp else 0.0
        rec = tp / (tp + fn) if tp + fn else 0.0
        rows.append({"tool": tool, "label": TOOL_LABELS[tool], "type": typ, "TP": tp, "FP": fp, "FN": fn,
                     "precision_%": round(100 * prec, 2), "recall_%": round(100 * rec, 2),
                     "F1": round(2 * prec * rec / (prec + rec), 4) if prec + rec else 0.0})
    return rows


def call_labels(tool, happy_vcf):
    """(POS, REF, ALT, BD) of every query call hap.py judged TP or FP (UNK = outside confident regions, dropped)."""
    rows = set()
    with gzip.open(happy_vcf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            bd = dict(zip(f[8].split(":"), f[10].split(":"))).get("BD")  # sample 2 = QUERY
            if bd in ("TP", "FP"):
                rows.add((tool, int(f[1]), f[3], f[4], bd))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--na12878_dir", default=os.environ.get("NA12878_DIR", os.path.join(DATA_DIR, "na12878_chr20")))
    ap.add_argument("--reference", default=None, help="Ensembl GRCh38 r114 primary assembly fasta "
                    "(default: <realpath(na12878_dir)>/../reference/ensembl_grch38_release114/...)")
    ap.add_argument("--rerun_happy", action="store_true", help="re-run hap.py into data/na12878_happy_rerun/")
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--check", action="store_true", help="assert the paper's NA12878 numbers")
    args = ap.parse_args()

    root = os.path.realpath(args.na12878_dir)
    reference = args.reference or os.path.join(os.path.dirname(root), "reference", "ensembl_grch38_release114",
                                               "Homo_sapiens.GRCh38.dna.primary_assembly.fa")
    bed = os.path.join(root, "giab", "confident_chr20_ens.bed")
    inputs = tool_inputs(root)
    os.makedirs(OUT_DIR, exist_ok=True)

    prefixes = {}
    for tool, (truth, query, prefix) in inputs.items():
        if args.rerun_happy:
            prefix = os.path.join(os.path.realpath(DATA_DIR), "na12878_happy_rerun", tool, f"{tool}_vs_giab_truth")
            if not os.path.isfile(prefix + ".summary.csv"):
                run_happy(truth, query, prefix, reference, bed, args.threads)
        prefixes[tool] = prefix

    rows, labels = [], set()
    for tool in ["varseek", "varseek_cosmic", "haplotypecaller", "mutect2", "strelka2", "varscan", "deepvariant"]:
        summary = prefixes[tool] + ".summary.csv"
        rows += confusion_rows(tool, summary)
        pd.read_csv(summary).to_csv(os.path.join(OUT_DIR, f"happy_{tool}.summary.csv"), index=False)
        if tool in UPSET_TOOLS:
            labels |= call_labels(tool, prefixes[tool] + ".vcf.gz")
    summary_df = pd.DataFrame(rows)
    summary_df.to_csv(os.path.join(OUT_DIR, "happy_all_tools_summary.csv"), index=False)
    lab = pd.DataFrame(sorted(labels, key=lambda r: (UPSET_TOOLS.index(r[0]), r[1], r[2], r[3])),
                       columns=["tool", "POS", "REF", "ALT", "BD"])
    lab.to_csv(os.path.join(OUT_DIR, "happy_call_labels.tsv.gz"), sep="\t", index=False)
    print(f"wrote {OUT_DIR}/happy_all_tools_summary.csv, happy_call_labels.tsv.gz ({len(lab):,} rows)")

    allrows = summary_df[summary_df["type"] == "ALL"].set_index("tool")
    print(allrows[["label", "TP", "FP", "FN", "recall_%", "precision_%"]].to_string())
    bad = []
    for tool, (rec, prec) in PAPER.items():
        r = allrows.loc[tool]
        got = (round(100 * r.TP / (r.TP + r.FN), 1), round(100 * r.TP / (r.TP + r.FP), 1))
        status = "OK" if got == (rec, prec) else "MISMATCH"
        if status != "OK":
            bad.append(tool)
        print(f"  paper {tool:16s} recall {rec:5.1f} precision {prec:5.1f} | here {got[0]:5.1f} {got[1]:5.1f}  {status}")
    v = allrows.loc["varseek_cosmic"]
    print(f"  COSMIC track truth in confident regions: {v.TP + v.FN} (catalog-intersected truth file: 488 records)")
    if args.check and bad:
        sys.exit(f"paper numbers not reproduced for: {bad}")


if __name__ == "__main__":
    main()
