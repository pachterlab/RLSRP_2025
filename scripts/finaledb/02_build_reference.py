"""COSMIC CMC v104 GRCh38 genome VCRS reference for short cfDNA reads (k=31, w=27).

Same call as the genome COSMIC reference in ../../notebooks/Fig2_Supp7_NA12878.ipynb (shorten_repetitive_regions,
removal of VCRSs sharing a k-mer with the GRCh38 primary assembly via bowtie2), except:
  - k=31, w=27 instead of k=51, w=45: most Snyder et al. 2016 runs are single-stranded libraries with
    adapter-trimmed mates of ~35-45 bp, which cannot contain a 51-mer (w = k - 4 as in the prebuilt refs);
  - CMC v104 (the version COSMIC currently serves; v101 is no longer downloadable).

usage: python 02_build_reference.py ROOT THREADS
"""
import json, os, sys, time
import varseek as vk

ROOT, threads = sys.argv[1], int(sys.argv[2])
k, w = 31, 27
ref_dir = f"{ROOT}/reference"
sequences = f"{ref_dir}/ensembl_grch38_release114/Homo_sapiens.GRCh38.dna.primary_assembly.fa"
variants = f"{ROOT}/cosmic/CMC_v104_GRCh38_seq_id_variant.tsv"
out = f"{ROOT}/vk_ref_cmc104_k{k}_w{w}"
os.makedirs(out, exist_ok=True)

t0 = time.time()
vk.ref(
    variants=variants,
    sequences=sequences,
    seq_id_column="seq_id",
    var_column="variant",
    remove_alignment_to_reference=True,
    species=None,
    alignment_to_reference_dna=sequences,
    alignment_to_reference_type="genome",
    alignment_to_reference_aligner="bowtie2",
    out=out,
    reference_out_dir=ref_dir,
    vcrs_unfiltered_fasta_out=f"{out}/vcrs_unfiltered.fa",
    save_variants_updated_dataframe=False,
    index_out=f"{out}/vcrs_index.idx",
    vcrs_t2g_out=f"{out}/vcrs_t2g.txt",
    w=w,
    k=k,
    max_homopolymer_length=None,
    min_unique_triplets=None,
    shorten_repetitive_regions=True,
    threads=threads,
)
json.dump({"vk_ref_seconds": time.time() - t0, "k": k, "w": w}, open(f"{out}/build_time.json", "w"))
print("VCRSs:", sum(1 for _ in open(f"{out}/vcrs_t2g.txt")), "time (min):", (time.time() - t0) / 60)
