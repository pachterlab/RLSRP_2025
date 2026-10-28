"""Fig. 1 (b-d, f-k): COSMIC genotyping of the Darmanis et al. Smart-seq2 glioblastoma data (GSE84465 / PRJNA330719).

Panel (a) is a hand-drawn schematic (no script). Panel (e) comes from figures/fig1e_suppfig3_ccle.py.

Panels produced (figures/output/Fig1/)
--------------------------------------
    Fig1b_pca_astrocytes.pdf                 PCA (gene expression) of healthy vs neoplastic astrocytes
    Fig1c_fcv_neoplastic_vs_healthy.pdf      variant FCV scatter, neoplastic vs healthy astrocytes        [cBio genes run]
    Fig1d_logfc_vs_max_fcv.pdf               gene logFC vs max cancer-specific neoplastic FCV            [cBio genes run]
    Fig1f_heatmap_top50_fcv.pdf              FCV of top 50 cancer-specific variants across 12 cell types [cBio genes run]
    Fig1g_volcano_C3_c4989CT.pdf             DE in neoplastic cells with vs without C3:c.4989C>T
    Fig1h_pc1_vs_total_mutations.pdf         PC1 score vs total COSMIC CMC mutations per cell (the circle around the
                                             selected cell and its barcode label were added by hand)
    Fig1i_pc1_loadings.pdf                   PC1 loadings with cBioPortal genes labelled
    Fig1j_violins_cell<barcode>.pdf          per-gene COSMIC mutation counts (non-astrocytes) + selected cell (black)
    Fig1k_lollipop_<GENE>.pdf (THBS1, ACTB, FOS, SPP1) + Fig1k_legend_*.pdf  lollipops v1.7.2 plots for that cell

All panels come from notebooks/Fig1_single_cell_analysis.ipynb, executed twice:
    do_cbio_gene_filtering=False -> b, g, h, i, j, k (and variants_df_astrocytes.csv / genes_grouped_df_astrocytes.csv,
                                    the inputs of fig1e_suppfig3_ccle.py)
    do_cbio_gene_filtering=True  -> c, d, f   (variants restricted to genes mutated in >=10 TCGA GBM samples + EGFR/SOX9/NFIB)
notebooks/Fig1_single_cell_analysis_cbio_genes_only.ipynb is an older copy of the same notebook hard-coded to
do_cbio_gene_filtering=True (it stops before the PC1/violin/lollipop section and titles the volcano "allele vs WT
allele", unlike Fig1g); it is redundant with the do_cbio_gene_filtering=True run and is not used.

Inputs (all fetched/derived by this script into data/ unless noted)
-------------------------------------------------------------------
Box (processed vk count output, see below):
    glioblastoma_smartseq_adata_vcrs             -> data/vk_count_out_fig1/adata_cleaned.h5ad (1.7 GB)
    glioblastoma_smartseq_adata_reference_genome -> data/vk_count_out_fig1/adata_reference_genome_cleaned.h5ad
Public metadata (copies tracked in figures/source_data/gbm_smartseq/; re-fetched with --refetch-metadata):
    SraRunTable.csv     PRJNA330719 runs (NCBI SRA runinfo) joined to BioSample attributes (plate_id, well,
                        tsne_cluster, cell_type, neoplastic, Patient_ID, tissue) via NCBI E-utilities
    Mutated_Genes.txt   cBioPortal "Mutated Genes" table of gbm_tcga_pan_can_atlas_2018 (REST: /api/mutated-genes/fetch);
                        239 genes are mutated in >=10 samples, as in Supp. Fig. S3b
    GBM_metadata.csv    gbmseq.org metadata (from http://storage.googleapis.com/gbmseqrawdata/rawData.zip, 766 MB);
                        only displayed by the notebook, no panel depends on it
Ensembl GRCh37 release 93 (ftp.ensembl.org/pub/grch37/release-93): Homo_sapiens.GRCh37.87.gtf (-> t2g.txt),
    Homo_sapiens.GRCh37.cdna.all.fa and Homo_sapiens.GRCh37.cds.all.fa (CDS->cDNA conversion of COSMIC)
COSMIC (licensed, must be obtained by the user; free for academic use):
    CancerMutationCensus_AllData_v101_GRCh37.tsv (COSMIC CMC v101, GRCh37), given with --cosmic-tsv or placed at
    data/reference/cosmic/CancerMutationCensus_AllData_Tsv_v101_GRCh37/. It is converted locally (no credentials)
    to ..._mutation_workflow.csv with gget.cosmic's own processing (gget_mutate=True, keep_genome_info=True,
    remove_duplicates=True) followed by varseek's CDS->cDNA conversion (adds mutation_cdna and header =
    seq_ID:mutation_cdna), which is what vk ref did to that file in the original run.
    The COSMIC Cancer Gene Census (Cosmic_CancerGeneCensus_v101_GRCh37.tsv) is optional: it only annotates
    ROLE_IN_CANCER etc. for an exploratory violin plot that is not in the manuscript.
lollipops v1.7.2 (https://github.com/joiningdata/lollipops/releases) -> data/tools/lollipops/lollipops; needs
    internet access (UniProt/Pfam lookups). rsvg-convert converts its SVGs to PDF.

Upstream long runs that produced the Box inputs (documented, NOT re-run)
-----------------------------------------------------------------------
    python scripts/run_vk_ref_cosmic.py                 # vk ref, COSMIC CMC v101 cDNA, w=47 k=51
    python scripts/run_vk_count_glioblastoma_smartseq.py  # prefetch/fasterq-dump PRJNA330719 (3,589 cells, ~2.3 TB
        # FASTQ), vk count --technology bulk (fastp QC, kb count on the VCRS index, vk clean min_counts=2), and
        # kb count against Ensembl GRCh37 release 93 for adata_reference_genome_cleaned.h5ad
    vk count assigns barcodes AAAA... to the FASTQ pairs in sorted SRR order (SRR3934349 -> AAAAAAAAAAAAAAAA, ...),
    which is how the notebook maps cells to SRA metadata when kb_info.json is not available.

Usage (from the repo root):
    python figures/fig1_gbm_smartseq.py [--cosmic-tsv PATH] [--refetch-metadata]
"""
import argparse
import gzip
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.request
import xml.etree.ElementTree as ET

import nbformat
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import DATA_DIR, NOTEBOOKS_DIR, SOURCE_DATA_DIR, collect, download, out_dir_for, run_notebook  # noqa: E402

FIGURE = "Fig1"
BOX = {
    "adata_vcrs": "https://caltech.box.com/shared/static/y5pt49dcdsxotkpgccz8a49zk2zjbj28.h5ad",
    "adata_reference_genome": "https://caltech.box.com/shared/static/5xgfoia9ams7sjvpcoqpdftd7ap5n18n.h5ad",
}
NOTEBOOK = os.path.join(NOTEBOOKS_DIR, "Fig1_single_cell_analysis.ipynb")
VK_COUNT_OUT_DIR = os.path.join(DATA_DIR, "vk_count_out_fig1")
ANALYSIS_DIR_ALL = os.path.join(VK_COUNT_OUT_DIR, "analysis", "single_cell_analysis")
ANALYSIS_DIR_CBIO = os.path.join(VK_COUNT_OUT_DIR, "analysis", "single_cell_analysis_cbioportal_filtered")
SRA_RUN_TABLE = os.path.join(DATA_DIR, "glioblastoma_smartseq_fastq_data", "SraRunTable.csv")
REFERENCE_DIR = os.path.join(DATA_DIR, "reference")
ENSEMBL_DIR = os.path.join(REFERENCE_DIR, "ensembl_grch37_release93")
ENSEMBL_FTP = "https://ftp.ensembl.org/pub/grch37/release-93"
COSMIC_DIR = os.path.join(REFERENCE_DIR, "cosmic", "CancerMutationCensus_AllData_Tsv_v101_GRCh37")
COSMIC_TSV = os.path.join(COSMIC_DIR, "CancerMutationCensus_AllData_v101_GRCh37.tsv")
COSMIC_CSV = os.path.join(COSMIC_DIR, "CancerMutationCensus_AllData_v101_GRCh37_mutation_workflow.csv")
SOURCE_DIR = os.path.join(SOURCE_DATA_DIR, "gbm_smartseq")
LOLLIPOPS_URL = "https://github.com/joiningdata/lollipops/releases/download/v1.7.2/lollipops_1.7.2_linux_amd64.tar.gz"
LOLLIPOPS_BIN = os.path.join(DATA_DIR, "tools", "lollipops", "lollipops")
LOLLIPOP_GENES = ["THBS1", "ACTB", "FOS", "SPP1"]  # the four genes shown in Fig. 1k
SELECTED_CELL_PC1_RANK = 3  # cell_rank = 2 (0-based) in the notebook: 3rd-highest PC1 cell, circled in Fig. 1h


# ----------------------------------------------------------------------------------------------------------------
# input retrieval
# ----------------------------------------------------------------------------------------------------------------
def _get(url, data=None, headers=None, tries=6):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=headers or {})
            with urllib.request.urlopen(req, timeout=300) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            err = e
            time.sleep(5 * (i + 1))
    raise err


def fetch_sra_run_table(out_path):
    """SraRunTable.csv for PRJNA330719 with the BioSample attribute columns the notebook uses."""
    runinfo = pd.read_csv(io.BytesIO(_get("https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA330719")))
    runinfo = runinfo[runinfo["Run"].astype(str).str.startswith("SRR")]
    rows, ids = [], runinfo["BioSample"].unique().tolist()
    for i in range(0, len(ids), 300):
        xml = _get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&id=" + ",".join(ids[i:i + 300]))
        for bs in ET.fromstring(xml).findall("BioSample"):
            rec = {"BioSample": bs.get("accession")}
            for a in bs.find("Attributes"):
                rec[a.get("attribute_name")] = a.text
            rows.append(rec)
        time.sleep(0.5)
    attrs = pd.DataFrame(rows).rename(columns={
        "plate id": "plate_id", "patient id": "Patient_ID", "tsne cluster": "tsne_cluster", "cell type": "cell_type"})
    keep = ["Run", "BioSample", "Experiment", "SampleName", "spots", "bases", "avgLength", "LibraryLayout", "Model"]
    table = runinfo[keep].merge(attrs, on="BioSample", how="left").sort_values("Run")
    assert len(table) == 3589 and table["tsne_cluster"].notna().all(), "unexpected PRJNA330719 metadata"
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    table.to_csv(out_path, index=False)


def fetch_cbioportal_mutated_genes(out_path, study_id="gbm_tcga_pan_can_atlas_2018"):
    """The cBioPortal study-view 'Mutated Genes' table (same columns as its 'download' button)."""
    body = json.dumps({"studyIds": [study_id]}).encode()
    res = json.loads(_get("https://www.cbioportal.org/api/mutated-genes/fetch", data=body,
                          headers={"Content-Type": "application/json", "Accept": "application/json"}))
    df = pd.DataFrame(res)
    df = pd.DataFrame({
        "Gene": df["hugoGeneSymbol"],
        "# Mut": df["totalCount"],
        "#": df["numberOfAlteredCases"],
        "Profiled Samples": df["numberOfProfiledCases"],
    })
    df["Freq"] = (100 * df["#"] / df["Profiled Samples"]).round(1).astype(str) + "%"
    df = df.sort_values("#", ascending=False)
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    df.to_csv(out_path, sep="\t", index=False)


def fetch_gbm_metadata(out_path):
    zip_path = download("http://storage.googleapis.com/gbmseqrawdata/rawData.zip", os.path.join(DATA_DIR, "gbmseq", "rawData.zip"))
    with open(out_path, "wb") as f:
        subprocess.run(["unzip", "-p", zip_path, "GBM_data_and_metadata/GBM_metadata.csv"], stdout=f, check=True)


def _source_copy(name, fetch_fn, dests, refetch):
    """Use the tracked copy in figures/source_data/gbm_smartseq/ (fetching it first if missing or --refetch-metadata)."""
    src = os.path.join(SOURCE_DIR, name)
    if refetch or not os.path.isfile(src):
        print(f"fetching {name}")
        fetch_fn(src)
    for d in dests:
        os.makedirs(os.path.dirname(d), exist_ok=True)
        shutil.copy2(src, d)


def _download_gunzip(url, out_path):
    if os.path.isfile(out_path) and os.path.getsize(out_path) > 0:
        return out_path
    gz = download(url, out_path + ".gz")
    with gzip.open(gz, "rb") as fi, open(out_path + ".tmp", "wb") as fo:
        shutil.copyfileobj(fi, fo)
    os.replace(out_path + ".tmp", out_path)
    os.remove(gz)
    return out_path


def make_t2g(gtf_path, t2g_path):
    """kb-ref-style t2g (transcript.version, gene.version, gene_name, ...) from the Ensembl GTF."""
    attr = re.compile(r'(\S+) "([^"]*)"')
    with open(gtf_path) as fi, open(t2g_path + ".tmp", "w") as fo:
        for line in fi:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] != "transcript":
                continue
            a = dict(attr.findall(f[8]))
            tid = a["transcript_id"] + ("." + a["transcript_version"] if "transcript_version" in a else "")
            gid = a["gene_id"] + ("." + a["gene_version"] if "gene_version" in a else "")
            fo.write("\t".join([tid, gid, a.get("gene_name", a["gene_id"]), a.get("transcript_name", tid), f[0], f[3], f[4], f[6]]) + "\n")
    os.replace(t2g_path + ".tmp", t2g_path)


def prepare_ensembl_grch37():
    os.makedirs(ENSEMBL_DIR, exist_ok=True)
    t2g = os.path.join(ENSEMBL_DIR, "t2g.txt")
    if not os.path.isfile(t2g):
        gtf = _download_gunzip(f"{ENSEMBL_FTP}/gtf/homo_sapiens/Homo_sapiens.GRCh37.87.gtf.gz", os.path.join(ENSEMBL_DIR, "Homo_sapiens.GRCh37.87.gtf"))
        make_t2g(gtf, t2g)
    cdna = _download_gunzip(f"{ENSEMBL_FTP}/fasta/homo_sapiens/cdna/Homo_sapiens.GRCh37.cdna.all.fa.gz", os.path.join(ENSEMBL_DIR, "Homo_sapiens.GRCh37.cdna.all.fa"))
    cds = _download_gunzip(f"{ENSEMBL_FTP}/fasta/homo_sapiens/cds/Homo_sapiens.GRCh37.cds.all.fa.gz", os.path.join(ENSEMBL_DIR, "Homo_sapiens.GRCh37.cds.all.fa"))
    return t2g, cdna, cds


def prepare_cosmic_csv(cosmic_tsv=None):
    """Build the COSMIC CMC v101 GRCh37 *_mutation_workflow.csv from the (licensed) raw TSV without credentials."""
    if os.path.isfile(COSMIC_CSV):
        return COSMIC_CSV
    os.makedirs(COSMIC_DIR, exist_ok=True)
    if not os.path.isfile(COSMIC_TSV):
        if not cosmic_tsv or not os.path.isfile(cosmic_tsv):
            sys.exit(f"COSMIC CMC v101 GRCh37 TSV not found. Download CancerMutationCensus_AllData_Tsv_v101_GRCh37.tar from "
                     f"https://cancer.sanger.ac.uk/cosmic/download (account required) and pass --cosmic-tsv PATH or place it at {COSMIC_TSV}")
        os.symlink(os.path.abspath(cosmic_tsv), COSMIC_TSV)
    _, cdna, cds = prepare_ensembl_grch37()

    import gget
    import gget.gget_cosmic as gget_cosmic
    from varseek.utils.varseek_build_utils import convert_mutation_cds_locations_to_cdna

    # gget.cosmic only post-processes a database it has just downloaded; point its downloader at the local TSV instead.
    original_select_reference = gget_cosmic.select_reference
    gget_cosmic.select_reference = lambda *args, **kwargs: (COSMIC_TSV, True)
    try:
        gget.cosmic(None, grch_version=37, cosmic_version=101, out=os.path.dirname(COSMIC_DIR), cosmic_project="cancer",
                    download_cosmic=True, gget_mutate=True, keep_genome_info=True, remove_duplicates=True)
    finally:
        gget_cosmic.select_reference = original_select_reference
    # gget writes <tsv>_mutation_workflow.csv next to the TSV (a symlink here)
    # (that is the final COSMIC_CSV path, so move it aside until the cDNA columns are added)
    produced = COSMIC_CSV.replace(".csv", "_gget_only.csv")
    os.replace(COSMIC_TSV.replace(".tsv", "_mutation_workflow.csv"), produced)
    df = pd.read_csv(produced)
    df, _ = convert_mutation_cds_locations_to_cdna(input_csv_path=df, cdna_fasta_path=cdna, cds_fasta_path=cds, verbose=True, strip_leading_Ns_cds=True)
    df["header"] = df["seq_ID"].astype(str) + ":" + df["mutation_cdna"].astype(str)
    df.loc[df["mutation_cdna"].isna(), "header"] = None
    df.to_csv(COSMIC_CSV + ".tmp", index=False)
    os.replace(COSMIC_CSV + ".tmp", COSMIC_CSV)
    os.remove(produced)
    return COSMIC_CSV


def prepare_lollipops():
    found = shutil.which("lollipops")
    if found:
        return found
    if not os.path.isfile(LOLLIPOPS_BIN):
        tgz = download(LOLLIPOPS_URL, os.path.join(os.path.dirname(LOLLIPOPS_BIN), os.path.basename(LOLLIPOPS_URL)))
        with tarfile.open(tgz) as t:
            t.extract("lollipops", os.path.dirname(LOLLIPOPS_BIN))
    return LOLLIPOPS_BIN


def prepare_inputs(cosmic_tsv=None, refetch_metadata=False):
    download(BOX["adata_vcrs"], os.path.join(VK_COUNT_OUT_DIR, "adata_cleaned.h5ad"))
    download(BOX["adata_reference_genome"], os.path.join(VK_COUNT_OUT_DIR, "adata_reference_genome_cleaned.h5ad"))
    _source_copy("SraRunTable.csv", fetch_sra_run_table, [SRA_RUN_TABLE], refetch_metadata)
    _source_copy("Mutated_Genes.txt", fetch_cbioportal_mutated_genes,
                 [os.path.join(d, "Mutated_Genes.txt") for d in (ANALYSIS_DIR_ALL, ANALYSIS_DIR_CBIO)], refetch_metadata)
    _source_copy("GBM_metadata.csv", fetch_gbm_metadata,
                 [os.path.join(d, "GBM_metadata.csv") for d in (ANALYSIS_DIR_ALL, ANALYSIS_DIR_CBIO)], refetch_metadata)
    prepare_ensembl_grch37()
    prepare_cosmic_csv(cosmic_tsv)
    prepare_lollipops()


# ----------------------------------------------------------------------------------------------------------------
# notebook execution
# ----------------------------------------------------------------------------------------------------------------
EXECUTED_DIR = os.path.join(DATA_DIR, "executed_notebooks")


def run_single_cell_notebook(do_cbio_gene_filtering):
    tag = "cbio_genes" if do_cbio_gene_filtering else "all_genes"
    executed = os.path.join(EXECUTED_DIR, f"Fig1_single_cell_analysis_{tag}.ipynb")
    out_dir = ANALYSIS_DIR_CBIO if do_cbio_gene_filtering else ANALYSIS_DIR_ALL
    if do_cbio_gene_filtering:  # only c, d, f are taken from this run; drop the per-cell violin/lollipop section (it assumes SPP1/GFAP variants exist, which the cBio filter removes)
        skip = ("lollipops", "protein_mutation_list", "make_violin_plot")
    else:
        shutil.rmtree(os.path.join(out_dir, "lollipops"), ignore_errors=True)  # notebook skips existing SVGs
        skip = ()
    print(f"executing {os.path.basename(NOTEBOOK)} with do_cbio_gene_filtering={do_cbio_gene_filtering} -> {executed}")
    # the notebook derives out_dir (and the metadata paths inside it) from do_cbio_gene_filtering in the same cell, so the
    # injected cell (placed after that cell) must override the derived paths too
    overrides = {
        "do_cbio_gene_filtering": do_cbio_gene_filtering,
        "child_out_dir": os.path.basename(out_dir),
        "out_dir": out_dir,
        "cbioportal_mutated_genes_path": os.path.join(out_dir, "Mutated_Genes.txt"),
        "gbm_metadata_path": os.path.join(out_dir, "GBM_metadata.csv"),
    }
    run_notebook(NOTEBOOK, executed, overrides=overrides, skip_cells_containing=skip)
    return executed


def selected_cell_barcode(executed_all):
    """Barcode of the 3rd-highest-PC1 cell, as printed by the violin-plot cell of the executed notebook."""
    nb = nbformat.read(executed_all, as_version=4)
    pat = re.compile(rf"Top PC1 Cell #{SELECTED_CELL_PC1_RANK}, total COSMIC CMC mutations (\d+) \(barcode (\w+)\)")
    for c in nb.cells:
        for o in c.get("outputs", []):
            m = pat.search(o.get("text", ""))
            if m:
                return m.group(2), int(m.group(1))
    raise RuntimeError("selected cell barcode not found in executed notebook output")


def svg_to_pdf(svg, pdf):
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", pdf, svg], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--cosmic-tsv", help="path to CancerMutationCensus_AllData_v101_GRCh37.tsv (licensed COSMIC CMC)")
    parser.add_argument("--refetch-metadata", action="store_true", help="re-download SRA/cBioPortal/gbmseq metadata")
    parser.add_argument("--skip-run", action="store_true", help="only collect panels from a previous run")
    args = parser.parse_args()

    if not args.skip_run:
        prepare_inputs(args.cosmic_tsv, args.refetch_metadata)
        run_single_cell_notebook(do_cbio_gene_filtering=False)
        run_single_cell_notebook(do_cbio_gene_filtering=True)

    barcode, n_mut = selected_cell_barcode(os.path.join(EXECUTED_DIR, "Fig1_single_cell_analysis_all_genes.ipynb"))
    print(f"selected cell (PC1 rank {SELECTED_CELL_PC1_RANK}): {barcode}, {n_mut} COSMIC CMC mutations")

    a, c = ANALYSIS_DIR_ALL, ANALYSIS_DIR_CBIO
    tmp_pdf_dir = os.path.join(a, "lollipops_pdf")
    os.makedirs(tmp_pdf_dir, exist_ok=True)
    lollipop_map = {}
    for gene in LOLLIPOP_GENES:
        svg = os.path.join(a, "lollipops", f"{gene}.svg")
        if os.path.isfile(svg):
            svg_to_pdf(svg, os.path.join(tmp_pdf_dir, f"{gene}.pdf"))
        lollipop_map[os.path.join(tmp_pdf_dir, f"{gene}.pdf")] = f"Fig1k_lollipop_{gene}.pdf"

    collect({
        os.path.join(a, "adata_reference_genome_astrocytes_pca.pdf"): "Fig1b_pca_astrocytes.pdf",
        os.path.join(c, "FCV_neoplastic_astrocyte_vs_FCV_healthy_astrocyte.pdf"): "Fig1c_fcv_neoplastic_vs_healthy.pdf",
        os.path.join(c, "astrocytes_logfc_vs_FCV.pdf"): "Fig1d_logfc_vs_max_fcv.pdf",
        os.path.join(c, "heatmap_top_variants_by_FCV.pdf"): "Fig1f_heatmap_top50_fcv.pdf",
        os.path.join(a, "volcano_plot_neoplastic_astrocytes_C3_c_4989C_T.pdf"): "Fig1g_volcano_C3_c4989CT.pdf",
        os.path.join(a, "total_mutations_vs_pc1.pdf"): "Fig1h_pc1_vs_total_mutations.pdf",
        os.path.join(a, "pc_loadings_line_pc1.pdf"): "Fig1i_pc1_loadings.pdf",
        os.path.join(a, f"violins_cell{barcode}_nonastrocyte.pdf"): f"Fig1j_violins_cell{barcode}.pdf",
        **lollipop_map,
        os.path.join(a, "lollipop_legend.pdf"): "Fig1k_legend_mutation_type.pdf",
        os.path.join(a, "lollipop_legend_frame.pdf"): "Fig1k_legend_frame.pdf",
    }, FIGURE)


if __name__ == "__main__":
    main()
