"""Supplementary Figs. S5 (geuvadisPopulation), S6 (geuvadisDownsampledPCA), S7 (geuvadisDownsampledHist):
population-level analysis of varseek genotypes across the Geuvadis RNA-seq samples (w=37, k=41 index).

Run from the repo root:  python figures/suppfig5_6_7_geuvadis_population.py

Panels
  figures/output/SuppFig5/
    SuppFig5a_pca_superpopulation.pdf            PCA (binarized variant matrix) coloured by superpopulation
    SuppFig5b_samples_per_variant_histogram.pdf  histogram of number of samples in which each variant is detected
    SuppFig5c_silhouette_and_recall_vs_fraction.pdf  silhouette score (PC1-2) and recall vs downsampled fraction
  figures/output/SuppFig6/
    SuppFig6{a..h}_pca_downsampled_{1,2,4,8,16,32,64,100}pct.pdf   PCA at each fraction
    SuppFig6_legend_superpopulation.pdf                              shared legend
  figures/output/SuppFig7/
    SuppFig7{a..h}_histogram_downsampled_{1,2,4,8,16,32,64,100}pct.pdf   samples-per-variant histogram at each fraction

How: notebooks/Fig2_Supp8_Supp9_geuvadis.ipynb (old file name; it now makes S5-S7, not Fig. 2) is executed headlessly.
Two cells are injected (the notebook file itself is not modified):
  - after the "Binarize" plot_pca cell: keep a copy of variants_binarized_pca_superpopulation.pdf (S5a, with legend),
    because the downsampling loop later overwrites that file with the title-only "Full Data" version (S6h);
  - after the downsampling loop: redraw the full-data histogram with the title used in the manuscript's S5b
    ("Variant count histogram on all data"); the loop's own version is S7h ("Full Data").
The 0.01% and 0.1% fractions are computed by the notebook and appear in S5c, but have no S6/S7 panels.

Inputs (all downloaded automatically; Box links in RLSRP_2025/constants.py)
  geuvadis_adata_vcrs_w37_k41                       vk count matrix, all Geuvadis RNA-seq samples
  geuvadis_adata_vcrs_downsampled_{0_0001..0_64}    same after downsampling reads to each fraction
  geuvadis_adata_reference_genome, geuvadis_adata_genotype (2.7 GB), geuvadis_variants  (loaded by the notebook;
                                                    not used for these panels)
  Ensembl GRCh37 GTF (release 87, ftp.ensembl.org) -> t2g.txt (figures/_geuvadis.py)

Upstream long runs that produced the inputs (documented, not re-run)
  python scripts/run_vk_ref_geuvadis.py     # 1000G exon variants -> vk ref index (w37/k41)
  python scripts/run_vk_count_geuvadis.py   # Geuvadis FASTQs -> vk count per sample -> adata_vcrs_combined_w37_k41.h5ad;
                                            # also the read-downsampled vk count runs -> *_downsampled_<fraction>.h5ad
"""
import os
import sys

import nbformat

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import DATA_DIR, NOTEBOOKS_DIR, collect, run_notebook  # noqa: E402
from _geuvadis import ensure_grch37_t2g, fetch  # noqa: E402

NB = os.path.join(NOTEBOOKS_DIR, "Fig2_Supp8_Supp9_geuvadis.ipynb")
NB_OUT = os.path.join(DATA_DIR, "geuvadis_analysis_total")  # notebook's out_dir
EXECUTED = os.path.join(DATA_DIR, "executed_notebooks")
FRACTIONS = ["0_01", "0_02", "0_04", "0_08", "0_16", "0_32", "0_64", "1_0"]
PCT = ["1", "2", "4", "8", "16", "32", "64", "100"]

KEEP_S5A_CELL = '''# injected by figures/suppfig5_6_7_geuvadis_population.py: keep the legend version (S5a) before the loop overwrites it
shutil.copy(os.path.join(out_dir, "variants_binarized_pca_superpopulation.pdf"),
            os.path.join(out_dir, "variants_binarized_pca_superpopulation_with_legend.pdf"))
'''
S5B_CELL = '''# injected by figures/suppfig5_6_7_geuvadis_population.py: S5b = full-data histogram with the manuscript title
assert downsampled_fraction == 1.0
make_count_histogram(adata_tmp, title="Variant count histogram on all data",
                     output_path=os.path.join(out_dir, "counts_histogram_all_data.pdf"))
'''


def main():
    fetch(["geuvadis_adata_reference_genome", "geuvadis_adata_genotype", "geuvadis_variants", "geuvadis_adata_vcrs_w37_k41"]
          + [f"geuvadis_adata_vcrs_downsampled_{f}" for f in ["0_0001", "0_001"] + FRACTIONS[:-1]])
    ensure_grch37_t2g()

    nb = nbformat.read(NB, as_version=4)
    i = next(i for i, c in enumerate(nb.cells) if c.cell_type == "code" and 'save_prefix=os.path.join(out_dir, "variants_binarized")' in c.source)
    nb.cells.insert(i + 1, nbformat.v4.new_code_cell(KEEP_S5A_CELL))
    j = next(j for j, c in enumerate(nb.cells) if c.cell_type == "code" and "for downsampled_fraction in downsampled_fractions:" in c.source)
    nb.cells.insert(j + 1, nbformat.v4.new_code_cell(S5B_CELL))
    os.makedirs(EXECUTED, exist_ok=True)
    patched = os.path.join(EXECUTED, "Fig2_Supp8_Supp9_geuvadis_patched.ipynb")
    nbformat.write(nb, patched)
    executed = run_notebook(patched, os.path.join(EXECUTED, "Fig2_Supp8_Supp9_geuvadis.executed.ipynb"))

    # print the S5c values
    out = nbformat.read(executed, as_version=4)
    for c in out.cells:
        if c.cell_type == "code" and c.source.strip() in ("recall_dict", "superpopulation_separation_scores_dict"):
            print(c.source.strip(), "=", c.outputs[0]["data"]["text/plain"])

    letters = "abcdefgh"
    s6 = {os.path.join(NB_OUT, "variants_binarized_pca_superpopulation.pdf" if f == "1_0" else f"pca_downsampled_{f}.pdf"):
          f"SuppFig6{letters[n]}_pca_downsampled_{PCT[n]}pct.pdf" for n, f in enumerate(FRACTIONS)}
    s6[os.path.join(NB_OUT, "pca_superpopulation_legend.pdf")] = "SuppFig6_legend_superpopulation.pdf"
    s7 = {os.path.join(NB_OUT, f"counts_histogram_fraction_{f}.pdf"): f"SuppFig7{letters[n]}_histogram_downsampled_{PCT[n]}pct.pdf"
          for n, f in enumerate(FRACTIONS)}
    collect({
        os.path.join(NB_OUT, "variants_binarized_pca_superpopulation_with_legend.pdf"): "SuppFig5a_pca_superpopulation.pdf",
        os.path.join(NB_OUT, "counts_histogram_all_data.pdf"): "SuppFig5b_samples_per_variant_histogram.pdf",
        os.path.join(NB_OUT, "superpopulation_separation_scores_and_recall_vs_downsampled_fraction.pdf"): "SuppFig5c_silhouette_and_recall_vs_fraction.pdf",
    }, "SuppFig5")
    collect(s6, "SuppFig6")
    collect(s7, "SuppFig7")


if __name__ == "__main__":
    main()
