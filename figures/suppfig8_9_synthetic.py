"""Supplementary Figs. S8 (simDetection, panels b-n) and S9 (simPrecision, panels a-c): synthetic bulk RNA-seq data.

Drives the plotting cells of notebooks/Fig2_Fig3_Supp4_variant_simulation_aggregate.ipynb (old figure numbering)
headlessly. Only the cells needed for these panels are executed (selected by a marker substring, see CELLS below);
the notebook itself is not modified. Exploratory cells and cells that read files that only existed on the original
analysis server (/data/..., /home/jmrich/..., data/simulated_data_output/...) are not run.

Panels produced (figures/output/<Figure>/):
    Supp8a      schematic of vk sim -- drawn manually, not produced by code
    Supp8b-d    UpSet plots of detection at variant read depth >= 3: substitutions (b), deletions (c), insertions (d;
                insertions + duplications)                                  notebook cell "make_upset(substitution_df"
    Supp8e      fraction of each indel type                                 cell "def plot_basic_mutation_types("
    Supp8f      variants per gene                                           cell "def compute_gene_id_fraction("
    Supp8g      fraction disrupting a homopolymer                           cell "def calculate_fraction_of_boolean_..."
    Supp8h-j    variant length (deletion, insertion, duplication)           cell "missed_indels_length_distribution_"
    Supp8k-m    unique triplets within 15 nt (deletion, insertion, duplication; the caption labels these k, m, n)
                                                                            cell "missed_indels_unique_triplets_local_"
    Supp8_legend                                                            cell "legend_missed_indels.pdf"
    Supp9a-c    precision vs. AD ALT (substitutions, deletions, insertions) cell "precision_vs_AD_ALT_substitution_only"
    (S9 tool legend: assembled manually; notebook cell "create_benchmarking_legend(tools, ...)" no longer matches
     the create_benchmarking_legend signature and drew line handles, not the circle markers of the manuscript legend)
    (e-n use indels with variant read depth >= 128 detected by varseek and <= 1 other tool vs. >= 2 other tools)

Inputs
------
1. unique_mcrs_df.parquet (374 MB) -> data/Fig2/unique_mcrs_df.parquet
   Box: https://caltech.box.com/shared/static/8r5hm12muvphr9msui6u5uiip2bq16nm.parquet (same URL as notebook cell 7).
   Upstream (long, not re-run): notebooks/Fig2_variant_simulation.ipynb (vk sim reads + varseek genotyping), then
   scripts/run_{gatk_haplotypecaller,gatk_mutect2,strelka,varscan,deepvariant}_for_benchmarking.py with the arguments in
   markdown cell 1 of the aggregate notebook.
2. figures/source_data/synthetic/indel_read_parents_depth128.csv.gz (tracked): WT and variant read-parent sequences of
   the indels used in S8e-n (needed for S8g and S8k-m). The notebook read these from
   data/simulated_data_output/mutation_metadata_df_updated_vk_info_exploded_with_synthetic_read_info.csv (columns
   wt_sequence_read_parent / mutant_sequence_read_parent), an intermediate of Fig2_variant_simulation.ipynb that is not
   on Box. The same read parents were rebuilt with vk build exactly as vk sim built them by
   scripts/sim_variant_calling/01_build_read_parents.py (-> varseek-examples/data/sim_variant_calling/read_parents.csv,
   275 MB); this script extracts the needed rows from that file once (only if the tracked table is missing).
3. GRCh37 transcript->gene table (S8f): built from Homo_sapiens.GRCh37.87.gtf (the GTF of Ensembl GRCh37 release 93)
   by figures/_geuvadis.ensure_grch37_t2g() -> data/reference/ensembl_grch37_release113/t2g.txt; the notebook expected
   data/reference/ensembl_grch37_release93/t2g.txt (kb ref output on the same GTF).

Usage (from the repo root):
    python figures/suppfig8_9_synthetic.py
"""
import os
import sys

import nbformat

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import DATA_DIR, NOTEBOOKS_DIR, REPO_DIR, SOURCE_DATA_DIR, collect, download, run_notebook  # noqa: E402
from fig2_recall_precision import ensure_valid_parquet  # noqa: E402

NOTEBOOK = os.path.join(NOTEBOOKS_DIR, "Fig2_Fig3_Supp4_variant_simulation_aggregate.ipynb")
UNIQUE_MCRS_DF_URL = "https://caltech.box.com/shared/static/8r5hm12muvphr9msui6u5uiip2bq16nm.parquet"
UNIQUE_MCRS_DF = os.path.join(DATA_DIR, "Fig2", "unique_mcrs_df.parquet")
NB_OUT = os.path.join(DATA_DIR, "Fig2", "suppfig8_9_notebook_out")  # notebook's fig2_output_dir (kept apart from Fig4 outputs)
READ_PARENTS_TABLE = os.path.join(SOURCE_DATA_DIR, "synthetic", "indel_read_parents_depth128.csv.gz")
READ_PARENTS_FULL = os.path.expanduser("~/Desktop/varseek-examples/data/sim_variant_calling/read_parents.csv")

# marker substrings (each must match exactly one code cell), in execution order
CELLS = [
    "from upsetplot import UpSet",                                            # imports
    'tools = ["varseek", "gatk_mutect2"',                                     # config
    'raise ValueError("unique_mcrs_df_path must be',                          # load unique_mcrs_df
    "fp_including_noncosmic_dict = {}",                                       # TP/FP/FN/TN columns
    'insertion_df = unique_mcrs_df.loc[unique_mcrs_df["vcrs_variant_type"].isin(["insertion", "duplication"])]',
    "precision_vs_AD_ALT_substitution_only",                                  # S9a-c
    "precision with AD_ALT >= {min_counts}",                                  # printed precision at AD_ALT >= 3
    "def make_upset(",
    "make_upset(substitution_df",                                             # S8b-d
    "indel_in_synthetic_data_detected_by_many_tools_df = indel_in_synthetic_data_df.loc[",
    "legend_missed_indels.pdf",                                               # S8 legend
    "def plot_basic_mutation_types(",                                         # S8e
    "semicolon_count = ",
    "def add_additional_mutation_info_columns(",
    "missed_indels_length_distribution_",                                     # S8h-j
    "def compute_gene_id_fraction(",                                          # S8f
    "<READ_PARENTS>",                                                         # replaces the mutation_metadata_df load
    "if 'wt_sequence' not in indel_in_synthetic_data_detected_by_many_tools_df.columns",
    "def insertion_disrupts_homopolymer(",
    'indel_in_synthetic_data_detected_by_many_tools_df["disrupts_homopolymer"]',
    "def calculate_fraction_of_boolean_column_per_variant_type_and_make_bar_plot(",  # S8g
    "missed_indels_unique_triplets_local_",                                   # S8k-m
]
T2G_LINE = 't2g_file = os.path.join(reference_dir, "ensembl_grch37_release93", "t2g.txt")'


def build_read_parents_table():
    """Extract read parents of the depth >= 128 indels from the rebuilt read_parents.csv (01_build_read_parents.py)."""
    import pandas as pd
    if os.path.isfile(READ_PARENTS_TABLE):
        return
    if not os.path.isfile(READ_PARENTS_FULL):
        sys.exit(f"{READ_PARENTS_TABLE} missing and {READ_PARENTS_FULL} not available; run "
                 "scripts/sim_variant_calling/01_build_read_parents.py (see its docstring)")
    df = pd.read_parquet(UNIQUE_MCRS_DF, columns=["vcrs_header", "number_of_reads_mutant", "vcrs_variant_type"])
    keep = set(df.loc[(df["number_of_reads_mutant"] >= 128) & df["vcrs_variant_type"].isin(["deletion", "insertion", "duplication"]), "vcrs_header"])
    rp = pd.read_csv(READ_PARENTS_FULL, usecols=["vcrs_header_sim", "wt_sequence", "vcrs_sequence"])
    rp = rp.loc[rp["vcrs_header_sim"].isin(keep)].drop_duplicates("vcrs_header_sim")
    rp = rp.rename(columns={"vcrs_header_sim": "vcrs_header", "wt_sequence": "wt_sequence_read_parent", "vcrs_sequence": "mutant_sequence_read_parent"})
    os.makedirs(os.path.dirname(READ_PARENTS_TABLE), exist_ok=True)
    rp[["vcrs_header", "wt_sequence_read_parent", "mutant_sequence_read_parent"]].to_csv(READ_PARENTS_TABLE, index=False)
    print(f"wrote {READ_PARENTS_TABLE} ({len(rp)} variants)")


def build_notebook(t2g_file, out_path):
    nb = nbformat.read(NOTEBOOK, as_version=4)
    code = [c for c in nb.cells if c.cell_type == "code"]
    cells = []
    for marker in CELLS:
        if marker == "<READ_PARENTS>":
            cells.append(nbformat.v4.new_code_cell(
                "# injected by figures/suppfig8_9_synthetic.py: read parents (see script docstring)\n"
                f"mutation_metadata_df = pd.read_csv({READ_PARENTS_TABLE!r})"))
            continue
        hits = [c for c in code if marker in c.source]
        if len(hits) != 1:
            raise RuntimeError(f"marker {marker!r} matched {len(hits)} cells in {NOTEBOOK}")
        cell = nbformat.v4.new_code_cell(hits[0].source)
        if T2G_LINE in cell.source:
            cell.source = cell.source.replace(T2G_LINE, f"t2g_file = {t2g_file!r}")
        cells.append(cell)
    nb.cells = cells
    nbformat.write(nb, out_path)
    return out_path


def main():
    ensure_valid_parquet(UNIQUE_MCRS_DF, UNIQUE_MCRS_DF_URL, download)
    build_read_parents_table()
    from _geuvadis import ensure_grch37_t2g
    t2g_file = ensure_grch37_t2g()

    os.makedirs(NB_OUT, exist_ok=True)
    # the notebook imports the RLSRP_2025 package; make it importable in the kernel without requiring `pip install -e .`
    os.environ["PYTHONPATH"] = os.pathsep.join(filter(None, [REPO_DIR, os.environ.get("PYTHONPATH")]))
    filtered = build_notebook(t2g_file, os.path.join(NB_OUT, "_aggregate_suppfig8_9_cells.ipynb"))
    run_notebook(filtered, os.path.join(NB_OUT, "aggregate_suppfig8_9_executed.ipynb"), overrides={"fig2_output_dir": NB_OUT})

    o = lambda name: os.path.join(NB_OUT, name)  # noqa: E731
    collect({
        o("upset_substitution_depth_min_3_max_subset_sizeNone.pdf"): "Supp8b_upset_substitutions_min_depth3.pdf",
        o("upset_deletion_depth_min_3_max_subset_sizeNone.pdf"): "Supp8c_upset_deletions_min_depth3.pdf",
        o("upset_insertion_depth_min_3_max_subset_sizeNone.pdf"): "Supp8d_upset_insertions_min_depth3.pdf",
        o("missed_indels_variant_type_fraction.pdf"): "Supp8e_indel_variant_type_fraction.pdf",
        o("missed_indels_gene_id_fraction.pdf"): "Supp8f_variants_per_gene.pdf",
        o("missed_indels_fraction_disrupts_homopolymer_fraction.pdf"): "Supp8g_homopolymer_fraction.pdf",
        o("missed_indels_length_distribution_deletion.pdf"): "Supp8h_length_deletions.pdf",
        o("missed_indels_length_distribution_insertion.pdf"): "Supp8i_length_insertions.pdf",
        o("missed_indels_length_distribution_duplication.pdf"): "Supp8j_length_duplications.pdf",
        o("missed_indels_unique_triplets_local_deletion.pdf"): "Supp8k_unique_triplets_deletions.pdf",
        o("missed_indels_unique_triplets_local_insertion.pdf"): "Supp8l_unique_triplets_insertions.pdf",
        o("missed_indels_unique_triplets_local_duplication.pdf"): "Supp8m_unique_triplets_duplications.pdf",
        o("legend_missed_indels.pdf"): "Supp8_legend.pdf",
    }, "Supp8")
    collect({
        o("precision_vs_AD_ALT_substitution_only.pdf"): "Supp9a_precision_vs_AD_ALT_substitutions.pdf",
        o("precision_vs_AD_ALT_deletion_only.pdf"): "Supp9b_precision_vs_AD_ALT_deletions.pdf",
        o("precision_vs_AD_ALT_insertion_only.pdf"): "Supp9c_precision_vs_AD_ALT_insertions.pdf",
    }, "Supp9")
    print_detection_summary()


def print_detection_summary():
    """Recompute the S8b-d numbers quoted in the Results text (depth >= 3)."""
    import pandas as pd
    tools = ["varseek", "gatk_mutect2", "gatk_haplotypecaller", "strelka2", "varscan", "deepvariant"]
    df = pd.read_parquet(UNIQUE_MCRS_DF, columns=["vcrs_variant_type", "number_of_reads_mutant", "included_in_synthetic_reads_mutant"]
                         + [f"mutation_detected_{t}" for t in tools])
    df = df.loc[df["included_in_synthetic_reads_mutant"] & (df["number_of_reads_mutant"] >= 3)]
    others = df[[f"mutation_detected_{t}" for t in tools[1:]]].any(axis=1)
    for name, types in [("substitutions", ["substitution"]), ("deletions", ["deletion"]), ("insertions", ["insertion", "duplication"])]:
        sub = df["vcrs_variant_type"].isin(types)
        n, vk = sub.sum(), df.loc[sub, "mutation_detected_varseek"]
        alone = (vk & ~others[sub]).sum()
        print(f"{name}: varseek missed {(~vk).sum()} of {n}; varseek alone {alone} ({100 * alone / n:.2f}%)")


if __name__ == "__main__":
    main()
