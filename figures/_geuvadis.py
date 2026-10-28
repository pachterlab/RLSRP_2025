"""Shared input handling for the Geuvadis supplementary-figure scripts (suppfig4_*, suppfig5_6_7_*).

Downloads the processed Geuvadis inputs from Caltech Box to the exact paths the notebooks expect (so the notebooks'
own download-if-missing branches are skipped), and builds the GRCh37 transcript-to-gene table (t2g.txt) that the
notebooks read from data/reference/ensembl_grch37_release113/t2g.txt.

Upstream, that t2g.txt was produced by `kb ref` on the GRCh37 genome + Homo_sapiens.GRCh37.87.gtf (see
scripts/run_vk_count_geuvadis.py). Building a kallisto index just to get the t2g is unnecessary, so here the same
columns (transcript_id.version, gene_id.version, gene_name, transcript_name, chrom, start, end, strand) are written
directly from the GTF. The notebooks only use columns 0-2 (with versions stripped).
"""
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import DATA_DIR, REPO_DIR, download  # noqa: E402

sys.path.insert(0, REPO_DIR)
from RLSRP_2025.constants import box_links_dict  # noqa: E402

SEQ_BASE = os.path.join(DATA_DIR, "geuvadis_data_base")
GEUVADIS_REF_DIR = os.path.join(DATA_DIR, "reference", "geuvadis")
GRCH37_DIR = os.path.join(DATA_DIR, "reference", "ensembl_grch37_release113")
GTF_URL = "https://ftp.ensembl.org/pub/grch37/release-113/gtf/homo_sapiens/Homo_sapiens.GRCh37.87.gtf.gz"

# box_links_dict key -> local path (paths are those hard-coded in the notebooks)
BOX_INPUTS = {
    "geuvadis_adata_reference_genome": os.path.join(SEQ_BASE, "adata_reference_genome_combined.h5ad"),
    "geuvadis_adata_genotype": os.path.join(GEUVADIS_REF_DIR, "genotypes_adata_true.h5ad"),
    "geuvadis_variants": os.path.join(GEUVADIS_REF_DIR, "variants_transcriptome.parquet"),
    **{f"geuvadis_adata_vcrs_w{w}_k{k}": os.path.join(SEQ_BASE, f"adata_vcrs_combined_w{w}_k{k}.h5ad")
       for w, k in [(27, 31), (37, 41), (47, 51)]},
    "geuvadis_adata_vcrs_w37_k41_wxs": os.path.join(SEQ_BASE, "adata_vcrs_combined_w37_k41_wxs.h5ad"),
    **{f"geuvadis_adata_vcrs_downsampled_{f}": os.path.join(SEQ_BASE, f"adata_vcrs_combined_w37_k41_downsampled_{f}.h5ad")
       for f in ["0_0001", "0_001", "0_01", "0_02", "0_04", "0_08", "0_16", "0_32", "0_64"]},
}


def fetch(keys):
    for key in keys:
        print(f"[download] {key} -> {BOX_INPUTS[key]}", flush=True)
        download(box_links_dict[key], BOX_INPUTS[key])


def ensure_grch37_t2g():
    t2g = os.path.join(GRCH37_DIR, "t2g.txt")
    if os.path.isfile(t2g) and os.path.getsize(t2g) > 0:
        return t2g
    gtf_gz = download(GTF_URL, os.path.join(GRCH37_DIR, "Homo_sapiens.GRCh37.87.gtf.gz"))
    rows = []
    with gzip.open(gtf_gz, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[2] != "transcript":
                continue
            attrs = dict(a.strip().split(" ", 1) for a in fields[8].strip().rstrip(";").split(";") if a.strip())
            attrs = {key: val.strip('"') for key, val in attrs.items()}
            tid = f"{attrs['transcript_id']}.{attrs['transcript_version']}" if "transcript_version" in attrs else attrs["transcript_id"]
            gid = f"{attrs['gene_id']}.{attrs['gene_version']}" if "gene_version" in attrs else attrs["gene_id"]
            rows.append("\t".join([tid, gid, attrs.get("gene_name", ""), attrs.get("transcript_name", ""),
                                   fields[0], fields[3], fields[4], fields[6]]))
    tmp = t2g + ".part"
    with open(tmp, "w") as f:
        f.write("\n".join(rows) + "\n")
    os.replace(tmp, t2g)
    return t2g


if __name__ == "__main__":  # prefetch everything: python figures/_geuvadis.py
    fetch(BOX_INPUTS)
    ensure_grch37_t2g()
