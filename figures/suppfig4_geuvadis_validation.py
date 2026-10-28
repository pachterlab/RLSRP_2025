"""Supplementary Fig. S4 (geuvadisValidation; Figures/Supp4.pdf): validation of varseek on Geuvadis sample HG00377
(experiment E_GEUV_1_HG00377_1_M_120209_6, RNA-seq run ERR204838).

Run from the repo root:  python figures/suppfig4_geuvadis_validation.py

Panels -> figures/output/SuppFig4/
  a  SuppFig4a_upset_varseek_rna_vs_gatk_wgs.pdf       UpSet, varseek bulk RNA vs GATK HaplotypeCaller WGS (coding)
  b  SuppFig4b_upset_varseek_rna_wxs_vs_gatk_wgs.pdf   same, plus varseek on WES
  c  SuppFig4c_fn_pileup_explanation.pdf               bar chart: pileup status of variants missed by varseek
  d  SuppFig4d_fp_pileup_explanation.pdf               bar chart: pileup status of varseek-only variants
  e  SuppFig4e_fp_counts_by_pileup_status.pdf          strip plot: varseek counts of varseek-only variants by pileup status

How each panel is made
  (a), (b): notebooks/Supp6_geuvadis_validation_p1.ipynb executed headlessly (old file name; it is S4 now). (b) is the
      notebook's 3-way UpSet. (a) is the same sets restricted to varseek_rna and geuvadis_dna: a cell that draws it is
      injected right after the 3-way UpSet cell (the notebook's own 2-way "k-series" UpSet in its k loop picks its
      sample by positional index and so is not HG00377). The notebook also writes fp_df.parquet (varseek-only
      variants with their counts) and fns.txt, which (c)-(e) use.
  (c), (d), (e): from notebooks/Supp6_geuvadis_validation_p2.ipynb, which cannot be re-run here: it needs the
      ERR204838 FASTQs, a bowtie2 GRCh37 index plus a genome alignment of all reads (bowtie2 --very-sensitive -k 5),
      samtools mpileup at every variant, and ~1 Ensembl REST query per variant. Its results (the per-variant pileup
      status True/False/Undetermined printed by p2 cells 21 (FPs) and 41 (FNs), i.e. overall_out_modified_bam.txt and
      overall_out_fn_modified_bam.txt) were extracted from the committed notebook outputs into
      figures/source_data/geuvadis_validation/pileup_status_{fp,fn}.tsv (extract_pileup_tables() below regenerates
      them). The plotting code below is copied from p2 (plot_overall_bar_plot and the stripplot cell).
      Note: p2 drew (d) from hard-coded counts (221 / 97 / 1) left over from an earlier run, not from its own
      pileup loop result (211 / 88 / 1). This script plots the counts computed from the pileup table.

Inputs (all downloaded automatically; Box links in RLSRP_2025/constants.py)
  geuvadis_adata_vcrs_w{27,37,47}_k{31,41,51}  vk count matrices, all Geuvadis RNA-seq samples (k-series)
  geuvadis_adata_vcrs_w37_k41_wxs              vk count matrix on Geuvadis/1000G WES
  geuvadis_adata_reference_genome              kb count gene matrix (GRCh37)
  geuvadis_adata_genotype                      1000 Genomes phase 1 genotypes (GATK HaplotypeCaller WGS calls), 2.7 GB
  geuvadis_variants                            variants_transcriptome.parquet (HGVSc/HGVSg/dbSNP table of the index)
  Ensembl GRCh37 GTF (release 87, from ftp.ensembl.org) -> t2g.txt (figures/_geuvadis.py)
  figures/source_data/geuvadis_validation/pileup_status_{fp,fn}.tsv (tracked; see above)

Upstream long runs that produced the inputs (documented, not re-run)
  python scripts/run_vk_ref_geuvadis.py         # 1000G exon variants -> vk ref (w37/k41 and the w27/k31, w47/k51 series)
  python scripts/run_vk_count_geuvadis.py       # download Geuvadis FASTQs; vk count per sample; kb count gene matrix;
                                                # combined adata_vcrs_combined_w*_k*.h5ad, adata_reference_genome_combined.h5ad
  python scripts/run_vk_count_geuvadis_wxs.py   # same for the WES FASTQs -> adata_vcrs_combined_w37_k41_wxs.h5ad
  notebooks/Supp6_geuvadis_validation_p2.ipynb  # bowtie2 alignment of ERR204838 + samtools mpileup -> pileup status
"""
import ast
import os
import sys
import textwrap

import nbformat

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import DATA_DIR, NOTEBOOKS_DIR, SOURCE_DATA_DIR, collect, run_notebook  # noqa: E402
from _geuvadis import ensure_grch37_t2g, fetch  # noqa: E402

FIG = "SuppFig4"
EXPERIMENT = "E_GEUV_1_HG00377_1_M_120209_6"
SAMPLE = "HG00377"
NB_P1 = os.path.join(NOTEBOOKS_DIR, "Supp6_geuvadis_validation_p1.ipynb")
NB_P2 = os.path.join(NOTEBOOKS_DIR, "Supp6_geuvadis_validation_p2.ipynb")
NB_OUT = os.path.join(DATA_DIR, "geuvadis_analysis_supplement", EXPERIMENT)  # notebook's out_dir
SRC = os.path.join(SOURCE_DATA_DIR, "geuvadis_validation")
EXECUTED = os.path.join(DATA_DIR, "executed_notebooks")


UPSET_2WAY_CELL = f'''# injected by figures/suppfig4_geuvadis_validation.py: 2-way UpSet (S4a) from the same sets as the 3-way UpSet
_two_way = {{key: data_type_to_detected_variants[key] for key in ["varseek_rna", "geuvadis_dna"]}}
UpSet(from_contents(_two_way), subset_size='count', show_counts=True).plot()
plt.savefig(os.path.join(out_dir, f"upset_variants_detected_rna_vs_dna_sample_{{sample_title}}_w{{w}}_k{{k}}.pdf"))
plt.close("all")
'''


def extract_pileup_tables():
    """Regenerate source_data/geuvadis_validation/pileup_status_{fp,fn}.tsv from the stored outputs of p2."""
    import pandas as pd
    nb = nbformat.read(NB_P2, as_version=4)
    for marker, name in [("!cat {overall_txt_out}", "fp"), ("!cat {overall_txt_out_fn}", "fn")]:
        cell = next(c for c in nb.cells if c.cell_type == "code" and c.source.strip() == marker)
        text = "".join(o["text"] for o in cell.outputs if o.get("output_type") == "stream")
        rows = []
        for line in text.splitlines():
            for status in ("True", "False", "Undetermined"):
                prefix = f"{status} variants list: "
                if line.startswith(prefix):
                    rows += [(v, status) for v in ast.literal_eval(line[len(prefix):])]
        os.makedirs(SRC, exist_ok=True)
        pd.DataFrame(rows, columns=["variant_header", "pileup_status"]).to_csv(
            os.path.join(SRC, f"pileup_status_{name}.tsv"), sep="\t", index=False)


def run_p1():
    nb = nbformat.read(NB_P1, as_version=4)
    idx = next(i for i, c in enumerate(nb.cells) if c.cell_type == "code" and "from_contents(data_type_to_detected_variants)" in c.source)
    nb.cells.insert(idx + 1, nbformat.v4.new_code_cell(UPSET_2WAY_CELL))
    os.makedirs(EXECUTED, exist_ok=True)
    patched = os.path.join(EXECUTED, "Supp6_geuvadis_validation_p1_patched.ipynb")
    nbformat.write(nb, patched)
    # fp_df.parquet / fns.txt are only written if absent; remove stale copies so they always come from this run
    for name in ["fp_df.parquet", "fns.txt"]:
        if os.path.isfile(os.path.join(NB_OUT, name)):
            os.remove(os.path.join(NB_OUT, name))
    run_notebook(patched, os.path.join(EXECUTED, "Supp6_geuvadis_validation_p1.executed.ipynb"))


def plot_overall_bar_plot(overall_results, wrap_width=None, out_file=None, title=None):  # copied from p2
    import matplotlib.pyplot as plt
    labels = list(overall_results.keys())
    values = list(overall_results.values())
    if wrap_width:
        labels = ['\n'.join(textwrap.wrap(label, wrap_width)) for label in labels]
    plt.figure()
    plt.bar(labels, values)
    plt.ylabel('Number of Variants')
    if title:
        plt.title(title)
    plt.tight_layout()
    if out_file:
        plt.savefig(out_file, dpi=300)
    plt.close()


def plot_pileup_panels(work):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd
    import seaborn as sns

    fn = pd.read_csv(os.path.join(SRC, "pileup_status_fn.tsv"), sep="\t")
    fp = pd.read_csv(os.path.join(SRC, "pileup_status_fp.tsv"), sep="\t")
    fn_counts = fn["pileup_status"].value_counts()
    fp_counts = fp["pileup_status"].value_counts()

    # consistency with the p1 run in this script
    fns_txt = set(open(os.path.join(NB_OUT, "fns.txt")).read().split())
    fp_df = pd.read_parquet(os.path.join(NB_OUT, "fp_df.parquet"))
    print(f"p1 (this run): {len(fns_txt)} FNs, {len(fp_df)} FPs; p2 pileup tables: {len(fn)} FNs (substitutions only), {len(fp)} FPs")
    print(f"  FN pileup tables not in this run's FN set: {len(set(fn.variant_header) - fns_txt)}; "
          f"FP pileup tables not in this run's FP set: {len(set(fp.variant_header) - set(fp_df.variant_header))}")
    print(f"  FP pileup counts: {fp_counts.to_dict()}")

    # (c) -- p2 cell 44
    plot_overall_bar_plot({
        "Variant detected in reads (FN)": int(fn_counts.get("True", 0)),
        "Variant not detected in reads (TN)": int(fn_counts.get("False", 0)),
        "Insufficient read alignment to variant position (TN)": int(fn_counts.get("Undetermined", 0)),
    }, wrap_width=20, out_file=os.path.join(work, "fn_bar_plot.pdf"),
        title='Variants not detected by varseek that were present in original variant calls')

    # (d) -- p2 cell 24
    plot_overall_bar_plot({
        "Variant detected in reads (TP)": int(fp_counts.get("True", 0)),
        "Variant not detected in reads (FP)": int(fp_counts.get("False", 0)),
        "Insufficient read alignment (FP?)": int(fp_counts.get("Undetermined", 0)),
    }, wrap_width=20, out_file=os.path.join(work, "fp_bar_plot.pdf"),
                          title='Variants detected by varseek that were absent in original variant calls')

    # (e) -- p2 cells 15, 25, 27: varseek counts (from p1's fp_df) of FP variants, coloured by pileup status
    true_variants = set(fp.loc[fp.pileup_status == "True", "variant_header"])
    hgvs_df = fp_df.rename(columns={"variant_count": "vcrs_count"})[["variant_header", "vcrs_count"]].copy()
    hgvs_df["true_variant"] = hgvs_df["variant_header"].isin(true_variants)
    fig, ax = plt.subplots(figsize=(6, 6))
    sns.stripplot(data=hgvs_df, x='true_variant', y='vcrs_count', hue='true_variant', order=[True, False],
                  hue_order=[True, False], dodge=False, palette={True: "blue", False: "orange"}, size=4, jitter=0.4, ax=ax)
    plt.xlabel('Variant status (via pileup)')
    plt.ylabel('Variant counts')
    plt.yscale("log", base=2)
    plt.title('Variants detected by varseek that were absent in original variant calls')
    plt.legend([], [], frameon=False)
    plt.tight_layout()
    plt.savefig(os.path.join(work, "alleged_FPs_vcrs_count_sorted_stacked.pdf"), dpi=300)
    plt.close()
    print(f"  (e): {hgvs_df.true_variant.sum()} True / {(~hgvs_df.true_variant).sum()} False points")


def main():
    if not all(os.path.isfile(os.path.join(SRC, f"pileup_status_{n}.tsv")) for n in ("fp", "fn")):
        extract_pileup_tables()
    fetch(["geuvadis_adata_reference_genome", "geuvadis_adata_genotype", "geuvadis_variants",
           "geuvadis_adata_vcrs_w27_k31", "geuvadis_adata_vcrs_w37_k41", "geuvadis_adata_vcrs_w47_k51",
           "geuvadis_adata_vcrs_w37_k41_wxs"])
    ensure_grch37_t2g()
    run_p1()
    work = os.path.join(DATA_DIR, "suppfig4_work")
    os.makedirs(work, exist_ok=True)
    plot_pileup_panels(work)
    collect({
        os.path.join(NB_OUT, f"upset_variants_detected_rna_vs_dna_sample_{SAMPLE}_w37_k41.pdf"): f"{FIG}a_upset_varseek_rna_vs_gatk_wgs.pdf",
        os.path.join(NB_OUT, f"upset_variants_detected_sample_{SAMPLE}_w37_k41.pdf"): f"{FIG}b_upset_varseek_rna_wxs_vs_gatk_wgs.pdf",
        os.path.join(work, "fn_bar_plot.pdf"): f"{FIG}c_fn_pileup_explanation.pdf",
        os.path.join(work, "fp_bar_plot.pdf"): f"{FIG}d_fp_pileup_explanation.pdf",
        os.path.join(work, "alleged_FPs_vcrs_count_sorted_stacked.pdf"): f"{FIG}e_fp_counts_by_pileup_status.pdf",
    }, FIG)


if __name__ == "__main__":
    main()
