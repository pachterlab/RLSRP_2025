"""Fig. 1e and Supp. Fig. S3 (a-f): COSMIC genotyping of 38 CCLE glioblastoma bulk RNA-seq samples vs. the Smart-seq2
glioblastoma single-cell data.

Panels produced
---------------
figures/output/Fig1/
    Fig1e_upset_variants_scrna_vs_ccle.pdf        UpSet of cancer-specific scRNA-seq variants vs CCLE variants (FSV >= 0.5)
figures/output/SuppFig3/
    SuppFig3a_ccle_fsv_histogram.pdf              FSV histogram of CCLE variants with the 0.5 cutoff
    SuppFig3b_upset_genes_cbio_scrna_ccle.pdf     UpSet of genes: cBioPortal (>=10 TCGA GBM samples) vs scRNA-seq vs CCLE
    SuppFig3c_variant_fcv_vs_fsv_all.pdf          scRNA-seq neoplastic FCV vs CCLE FSV, cancer-specific variants
    SuppFig3d_variant_fcv_vs_fsv_cbio.pdf         same, cBioPortal genes only (EGFR/C3/COL1A2/THBS1/SOX9 labelled)
    SuppFig3e_gene_max_fcv_vs_max_fsv_all.pdf     per gene max FCV vs max FSV
    SuppFig3f_gene_max_fcv_vs_max_fsv_cbio.pdf    same, cBioPortal genes only

All panels come from notebooks/Fig1_Supp3_ccle.ipynb (one exploratory, non-manuscript cell is skipped).

Inputs
------
Box: ccle_glioblastoma_adata_vcrs -> data/ccle_data_base/adata_vcrs_glioblastoma.h5ad (38 samples x 5.3M COSMIC variants)
From figures/fig1_gbm_smartseq.py (run automatically here if missing; do_cbio_gene_filtering=False run of
notebooks/Fig1_single_cell_analysis.ipynb):
    data/vk_count_out_fig1/analysis/single_cell_analysis/variants_df_astrocytes.csv
    data/vk_count_out_fig1/analysis/single_cell_analysis/genes_grouped_df_astrocytes.csv
    data/vk_count_out_fig1/analysis/single_cell_analysis/Mutated_Genes.txt   (cBioPortal, see fig1_gbm_smartseq.py)
    data/reference/cosmic/CancerMutationCensus_AllData_Tsv_v101_GRCh37/CancerMutationCensus_AllData_v101_GRCh37_mutation_workflow.csv
        (built from the licensed COSMIC CMC v101 GRCh37 TSV by fig1_gbm_smartseq.py; used for gene symbols and the
        size of the COSMIC universe in the hypergeometric test)

Upstream long runs that produced the Box input (documented, NOT re-run)
----------------------------------------------------------------------
    python scripts/run_vk_ref_cosmic.py   # vk ref, COSMIC CMC v101 cDNA, w=47 k=51
    python scripts/run_vk_count_ccle.py   # downloads the 38 CCLE GBM RNA-seq runs (ENA PRJNA523380; aliases in
        # RLSRP_2025/constants.py:ccle_glioblastoma_rnaseq_experiment_aliases), vk count --technology bulk per sample,
        # concatenated into adata_vcrs_glioblastoma.h5ad
(The notebook's header also lists scripts/run_vk_ref_geuvadis.py, which is not used by this analysis.)

Usage (from the repo root):
    python figures/fig1e_suppfig3_ccle.py [--cosmic-tsv PATH]   # --cosmic-tsv only needed if fig1_gbm_smartseq.py has not run
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import DATA_DIR, NOTEBOOKS_DIR, collect, download, run_notebook  # noqa: E402
import fig1_gbm_smartseq as fig1  # noqa: E402

BOX_CCLE_ADATA = "https://caltech.box.com/shared/static/87wm8dqdv0t271p7v275i2mul7ou6rzl.h5ad"
NOTEBOOK = os.path.join(NOTEBOOKS_DIR, "Fig1_Supp3_ccle.ipynb")
OUT_DIR = os.path.join(DATA_DIR, "ccle_analysis_total")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--cosmic-tsv", help="path to CancerMutationCensus_AllData_v101_GRCh37.tsv (licensed COSMIC CMC)")
    parser.add_argument("--skip-run", action="store_true", help="only collect panels from a previous run")
    args = parser.parse_args()

    if not args.skip_run:
        download(BOX_CCLE_ADATA, os.path.join(DATA_DIR, "ccle_data_base", "adata_vcrs_glioblastoma.h5ad"))
        sc_csvs = [os.path.join(fig1.ANALYSIS_DIR_ALL, f) for f in ("variants_df_astrocytes.csv", "genes_grouped_df_astrocytes.csv")]
        if not all(os.path.isfile(p) for p in sc_csvs):
            print("single-cell tables missing; running the all-genes Fig. 1 notebook first")
            fig1.prepare_inputs(args.cosmic_tsv)
            fig1.run_single_cell_notebook(do_cbio_gene_filtering=False)
        else:
            fig1.prepare_inputs(args.cosmic_tsv)  # cheap when already done; ensures Mutated_Genes.txt and the COSMIC csv
        # cells after the manuscript panels: the mutation-burden scatter assumes pandas>=2 value_counts() column names
        run_notebook(NOTEBOOK, os.path.join(fig1.EXECUTED_DIR, "Fig1_Supp3_ccle.ipynb"), skip_cells_containing=("gene_count_sc",))

    o = OUT_DIR
    collect({os.path.join(o, "upset_variants_detected_0_5_fsv_threshold_ccle.pdf"): "Fig1e_upset_variants_scrna_vs_ccle.pdf"}, "Fig1")
    collect({
        os.path.join(o, "cbio_fsv_histogram.pdf"): "SuppFig3a_ccle_fsv_histogram.pdf",
        os.path.join(o, "upset_genes_detected_0_5_fsv_threshold_ccle.pdf"): "SuppFig3b_upset_genes_cbio_scrna_ccle.pdf",
        os.path.join(o, "scatterplot_fsv_vs_fcv_0_5_fsv_threshold_ccle.pdf"): "SuppFig3c_variant_fcv_vs_fsv_all.pdf",
        os.path.join(o, "scatterplot_fsv_vs_fcv_0_5_fsv_threshold_ccle_labels_cbio.pdf"): "SuppFig3d_variant_fcv_vs_fsv_cbio.pdf",
        os.path.join(o, "scatterplot_max_gene_fcvorfsv_0_5_fsv_threshold_ccle.pdf"): "SuppFig3e_gene_max_fcv_vs_max_fsv_all.pdf",
        os.path.join(o, "scatterplot_max_gene_fcvorfsv_0_5_fsv_threshold_ccle_cbio_only.pdf"): "SuppFig3f_gene_max_fcv_vs_max_fsv_cbio.pdf",
    }, "SuppFig3")


if __name__ == "__main__":
    main()
