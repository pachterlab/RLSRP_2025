"""List the VCRSs that contain the Illumina TruSeq adapter core, which 05_analyze.py excludes.

Some COSMIC insertions (and VCRSs whose flanks overlap them) contain the TruSeq adapter
(AGATCGGAAGAGC, or its reverse complement GCTCTTCCGATCT). Reads with adapter read-through match these
VCRSs in every run, so they carry no information about the sample. For the CMC v104 k=31 reference,
this gives 32 VCRSs.

usage: python adapter_vcrs.py ROOT        (reads ROOT/vk_ref_*/vcrs.fa, writes ROOT/adapter_vcrs.txt)
"""
import glob
import re
import sys

ROOT = sys.argv[1]
fasta = glob.glob(f"{ROOT}/vk_ref_*/vcrs.fa")[0]
pat = re.compile("AGATCGGAAGAGC|GCTCTTCCGATCT")
n, adapter, header = 0, [], None
with open(fasta) as f:
    for line in f:
        if line[0] == ">":
            header = line[1:].strip()
        else:
            n += 1
            if pat.search(line):
                adapter.append(header)
open(f"{ROOT}/adapter_vcrs.txt", "w").write("\n".join(adapter) + "\n")
print(n, "VCRSs;", len(adapter), "contain the Illumina adapter core ->", f"{ROOT}/adapter_vcrs.txt")
