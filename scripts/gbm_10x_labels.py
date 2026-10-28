"""Malignant / non-malignant reference labels for the 10x Genomics 3' v3 glioblastoma sample (manuscript Fig. 3).

Reconstruction of the unsaved session code that wrote varseek-examples/data/gbm_10x/{gex_annotated.h5ad,
malignancy_reference.tsv} on 2026-08-11. The marker panels, QC thresholds, clustering parameters, infercnvpy
settings and the CNV call rule were recovered from the saved h5ad (uns params, obs columns) and by matching the
stored per-cell scores exactly; running this script reproduces every stored marker score, Leiden cluster,
compartment, CNV call and the final three-way label (see the comparison printed at the end).

Steps (Methods, "Variant calling in 3'-end-biased 10x Genomics glioblastoma data"):
  1. kb count matrix (counts_unfiltered/adata.h5ad, Ensembl GRCh38 r114 standard index) -> gene symbols via t2g,
     restricted to the 5,604 Cell Ranger barcodes (whitelist_cells.txt)
  2. QC: total UMIs >= 500, genes >= 200, mitochondrial fraction <= 20%  -> 5,258 cells
  3. normalize_total 1e4 + log1p; scanpy score_genes (random_state 0) for six marker panels
  4. 2,000 HVGs (seurat), PCA 50 (arpack), kNN 15, Leiden res 1.0 (igraph, 2 iterations, seed 0);
     each Leiden cluster takes the compartment whose mean panel score is highest
  5. infercnvpy (window 250, chrX/chrY excluded by default) with immune compartments (myeloid, lymphoid,
     immune_pan) as the diploid reference; cnv_chr7 / cnv_chr10 = per-cell mean of the inferred CNV over the
     chromosome's windows; cnv_malignant = cnv_chr7 > 0.02 and cnv_chr10 < -0.02
  6. marker_malignant = compartment == "glioma";
     malignant (hi-conf) = marker & CNV; normal (hi-conf) = immune compartment & neither; rest ambiguous

    python scripts/gbm_10x_labels.py [--data-dir data/gbm_10x] [--out-dir data/gbm_10x_labels_rebuild]
           [--t2g .../kb_standard_grch38/t2g.txt] [--gtf .../Homo_sapiens.GRCh38.114.gtf]

Runtime: ~5-10 min (infercnvpy dominates). Requires infercnvpy (tested with 0.6.1, scanpy 1.11.5 in varseek_fresh).
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VE = "/home/jrich/Desktop/varseek-examples/data"

PANELS = {
    "immune_pan": ["PTPRC"],
    "myeloid": ["CD14", "AIF1", "C1QB", "C1QA", "CSF1R", "ITGAM", "TYROBP", "FCER1G"],
    "lymphoid": ["CD3D", "CD3E", "CD2", "IL7R", "NKG7", "GZMA", "CCL5"],
    "oligo": ["MBP", "PLP1", "MOG", "MAG", "CNP"],
    "endothelial": ["PECAM1", "VWF", "CLDN5", "FLT1"],
    "glioma": ["SOX2", "GFAP", "OLIG1", "OLIG2", "EGFR", "PTPRZ1", "BCAN", "CHI3L1", "VIM"],
}
IMMUNE = ["myeloid", "lymphoid", "immune_pan"]
CNV_THRESH = 0.02


def load_gex(adata_path, t2g_path, keep_cells):
    """kb count output -> AnnData indexed by gene symbol (celltype_analysis.load_gex)."""
    import scanpy as sc
    a = sc.read_h5ad(adata_path)
    t2g = (pd.read_csv(t2g_path, sep="\t", header=None, usecols=[1, 2], names=["gene_id", "gene_name"], dtype=str)
           .drop_duplicates("gene_id").set_index("gene_id")["gene_name"])
    names = t2g.reindex(a.var_names)
    a.var["gene_id"] = a.var_names
    a.var["gene_name"] = names.fillna(pd.Series(a.var_names, index=a.var_names)).values
    a.var_names = pd.Index(a.var["gene_name"].astype(str))
    a.var_names_make_unique()
    a.var.index.name = None
    a.var = a.var.drop(columns=["gene_name"])
    keep = a.obs_names.intersection(pd.Index(keep_cells))
    return a[keep].copy()


def gene_positions(gtf, cache):
    """gene_name, chromosome, start, end for every `gene` record with a gene_name in the GTF."""
    if os.path.isfile(cache):
        return pd.read_csv(cache, sep="\t", header=None, names=["gene_name", "chromosome", "start", "end"], dtype=str)
    rows = []
    with open(gtf) as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "gene" or 'gene_name "' not in p[8]:
                continue
            rows.append((p[8].split('gene_name "')[1].split('"')[0], p[0], p[3], p[4]))
    df = pd.DataFrame(rows, columns=["gene_name", "chromosome", "start", "end"])
    os.makedirs(os.path.dirname(cache) or ".", exist_ok=True)
    df.to_csv(cache, sep="\t", header=False, index=False)
    return df


def main():
    import infercnvpy as cnv
    import scanpy as sc

    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=os.path.join(REPO, "data", "gbm_10x"))
    ap.add_argument("--out-dir", default=os.path.join(REPO, "data", "gbm_10x_labels_rebuild"))
    ap.add_argument("--t2g", default=f"{VE}/reference/kb_standard_grch38/t2g.txt")
    ap.add_argument("--gtf", default=f"{VE}/reference/ensembl_grch38_release114/Homo_sapiens.GRCh38.114.gtf")
    ap.add_argument("--gene-positions", default=f"{VE}/reference/ensembl_grch38_release114/gene_positions.tsv")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    B = a.data_dir

    wl = [l.strip() for l in open(f"{B}/whitelist_cells.txt") if l.strip()]
    ad = load_gex(f"{B}/kb_standard_out/counts_unfiltered/adata.h5ad", a.t2g, wl)
    print(f"{ad.n_obs} cells on the Cell Ranger on-list")
    ad.var["mt"] = ad.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(ad, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
    keep = (ad.obs["total_counts"] >= 500) & (ad.obs["n_genes_by_counts"] >= 200) & (ad.obs["pct_counts_mt"] <= 20)
    ad = ad[keep].copy()
    print(f"{ad.n_obs} cells after QC, median {np.median(ad.obs['total_counts']):.0f} UMI")

    ad.layers["counts"] = ad.X.copy()
    sc.pp.normalize_total(ad, target_sum=1e4)
    sc.pp.log1p(ad)
    for name, genes in PANELS.items():
        sc.tl.score_genes(ad, [g for g in genes if g in ad.var_names], score_name=f"score_{name}", random_state=0)

    sc.pp.highly_variable_genes(ad, n_top_genes=2000)
    sc.pp.pca(ad, n_comps=50, svd_solver="arpack", mask_var="highly_variable")
    sc.pp.neighbors(ad, n_neighbors=15)
    sc.tl.leiden(ad, resolution=1.0, key_added="leiden", flavor="igraph", n_iterations=2)
    cols = [f"score_{n}" for n in PANELS]
    winner = ad.obs.groupby("leiden", observed=True)[cols].mean().idxmax(axis=1).str.replace("score_", "", regex=False)
    ad.obs["compartment"] = ad.obs["leiden"].map(winner).astype("category")
    ad.obs["is_immune_ref"] = ad.obs["compartment"].isin(IMMUNE)
    print("compartments:", ad.obs["compartment"].value_counts().to_dict())

    pos = gene_positions(a.gtf, a.gene_positions).drop_duplicates("gene_name").set_index("gene_name")
    pos["chromosome"] = "chr" + pos["chromosome"].astype(str)
    for c in ("start", "end"):
        pos[c] = pd.to_numeric(pos[c], errors="coerce")
    main_ch = {f"chr{c}" for c in list(range(1, 23)) + ["X", "Y"]}
    for c in ("chromosome", "start", "end"):
        ad.var[c] = pos[c].reindex(ad.var_names).values
    ad.var.loc[~ad.var["chromosome"].isin(main_ch), "chromosome"] = np.nan
    ad = ad[:, ad.var["chromosome"].notna() & ad.var["start"].notna()].copy()

    ad.obs["cnv_reference"] = np.where(ad.obs["is_immune_ref"], "immune", "other")
    cnv.tl.infercnv(ad, reference_key="cnv_reference", reference_cat=["immune"], window_size=250)
    cnv.tl.pca(ad, n_comps=50)
    cnv.pp.neighbors(ad)
    cnv.tl.leiden(ad, key_added="cnv_leiden")
    cnv.tl.cnv_score(ad, groupby="cnv_leiden", key_added="cnv_score")
    Xc = ad.obsm["X_cnv"]
    Xc = Xc.toarray() if hasattr(Xc, "toarray") else np.asarray(Xc)
    cp = ad.uns["cnv"]["chr_pos"]
    starts = sorted(cp.values())

    def chrom_mean(ch):
        s = cp[ch]
        e = next((x for x in starts if x > s), Xc.shape[1])
        return Xc[:, s:e].mean(axis=1)

    ad.obs["cnv_chr7"] = chrom_mean("chr7")
    ad.obs["cnv_chr10"] = chrom_mean("chr10")
    ad.obs["cnv_malignant"] = (ad.obs["cnv_chr7"] > CNV_THRESH) & (ad.obs["cnv_chr10"] < -CNV_THRESH)
    ad.obs["marker_malignant"] = ad.obs["compartment"] == "glioma"
    print(ad.obs.groupby("compartment", observed=True)[["cnv_chr7", "cnv_chr10"]].mean().round(4).to_string())
    print(pd.crosstab(ad.obs["marker_malignant"], ad.obs["cnv_malignant"]).to_string())
    print(f"agreement: {(ad.obs['marker_malignant'] == ad.obs['cnv_malignant']).mean():.4f}")

    ref = pd.Series("ambiguous", index=ad.obs_names)
    ref[ad.obs["marker_malignant"] & ad.obs["cnv_malignant"]] = "malignant (hi-conf)"
    ref[(~ad.obs["marker_malignant"]) & (~ad.obs["cnv_malignant"]) & ad.obs["is_immune_ref"]] = "normal (hi-conf)"
    ref.index.name = "barcode"
    print("reference:", ref.value_counts().to_dict())
    ref.to_frame("reference").to_csv(f"{a.out_dir}/malignancy_reference.tsv", sep="\t")
    ad.write(f"{a.out_dir}/gex_annotated.h5ad")
    print(f"wrote {a.out_dir}/gex_annotated.h5ad + malignancy_reference.tsv")

    # ---- compare with the stored originals, if present ----
    orig_ref = f"{B}/malignancy_reference.tsv"
    if os.path.isfile(orig_ref) and os.path.realpath(orig_ref) != os.path.realpath(f"{a.out_dir}/malignancy_reference.tsv"):
        o = pd.read_csv(orig_ref, sep="\t", index_col=0)["reference"]
        same = o.reindex(ref.index).eq(ref)
        print(f"\n[compare] malignancy_reference.tsv: {same.sum()}/{len(ref)} cells identical "
              f"(same cell set: {set(o.index) == set(ref.index)})")
        orig_h5 = f"{B}/gex_annotated.h5ad"
        if os.path.isfile(orig_h5):
            import anndata
            g = anndata.read_h5ad(orig_h5, backed="r")
            ob = g.obs.reindex(ad.obs_names)
            for c in cols + ["cnv_chr7", "cnv_chr10", "cnv_score"]:
                print(f"[compare] {c:18s} max |diff| = {np.nanmax(np.abs(ob[c].values - ad.obs[c].values)):.3g}")
            for c in ["leiden", "compartment", "cnv_leiden", "cnv_malignant", "marker_malignant"]:
                print(f"[compare] {c:18s} identical: {(ob[c].astype(str).values == ad.obs[c].astype(str).values).mean():.4f}")
    sys.stdout.flush()


if __name__ == "__main__":
    main()
