"""Write the synthetic reads: 150-nt windows of each mutant/WT read parent at the starting indices recorded in
unique_mcrs_df, strand drawn per read, sequencing errors re-drawn at the original rate (0.1% per base; 85% substitutions,
10% 1-nt deletions, 5% 1-nt insertions), all base qualities 'I', plus 10,000 random cDNA reads.

Usage: python 02_write_reads.py <work_dir> <cdna.fa>
"""
import ast
import os
import random
import sys

import numpy as np
import pandas as pd

work_dir, cdna = sys.argv[1:3]
READ_LENGTH, ERROR_RATE, ERROR_DIST, N_RANDOM = 150, 0.001, (0.85, 0.10, 0.05), 10_000
rng = random.Random(42)
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def add_errors(seq):
    out, i = [], 0
    while i < len(seq):
        if rng.random() < ERROR_RATE:
            kind = rng.choices(("sub", "del", "ins"), weights=ERROR_DIST)[0]
            if kind == "sub":
                out.append(rng.choice([b for b in "ACGT" if b != seq[i]]))
            elif kind == "ins":
                out.append(seq[i]); out.append(rng.choice("ACGT"))
            # del: skip base
        else:
            out.append(seq[i])
        i += 1
    return "".join(out)


def parse_indices(x):
    if isinstance(x, str):
        x = ast.literal_eval(x.replace("][", ", "))  # lists from repeated sampling are stored concatenated
    if isinstance(x, (int, float)):
        return [] if x == 0 else [int(x)]
    return [int(v) for v in x]


variants = pd.read_parquet(os.path.join(work_dir, "included_variants.parquet"))
variants["header"] = variants["vcrs_header"].str.split(";").str[0]
parents = pd.read_csv(os.path.join(work_dir, "read_parents.csv"), usecols=["vcrs_header", "vcrs_sequence", "wt_sequence"]).rename(columns={"vcrs_header": "header"}).drop_duplicates("header")
variants = variants.merge(parents, on="header", how="left", validate="many_to_one")
assert variants["vcrs_sequence"].notna().all(), variants.loc[variants["vcrs_sequence"].isna(), "header"].head()

n_reads = {"mutant": 0, "wt": 0}
bad = 0
with open(os.path.join(work_dir, "synthetic_reads.fq"), "w") as fq:
    for row in variants.itertuples(index=False):
        for kind, parent, idx_col, n_col in (("mutant", row.vcrs_sequence, row.list_of_read_starting_indices_mutant, row.number_of_reads_mutant),
                                             ("wt", row.wt_sequence, row.list_of_read_starting_indices_wt, row.number_of_reads_wt)):
            starts = parse_indices(idx_col) if n_col > 0 else []
            assert len(starts) == int(n_col), (row.vcrs_header, kind, len(starts), n_col)
            for j, s in enumerate(starts):
                if s + READ_LENGTH > len(parent):
                    bad += 1
                    continue
                seq = parent[s:s + READ_LENGTH]
                if rng.random() < 0.5:
                    seq = rc(seq)
                seq = add_errors(seq)
                fq.write(f"@{row.header}_{kind}_{j}\n{seq}\n+\n{'I' * len(seq)}\n")
                n_reads[kind] += 1

    # random background reads from the transcriptome
    names, seqs, cur = [], [], []
    for line in open(cdna):
        if line.startswith(">"):
            if cur: seqs.append("".join(cur)); cur = []
            names.append(line[1:].split()[0])
        else:
            cur.append(line.strip())
    seqs.append("".join(cur))
    long_ids = [i for i, s in enumerate(seqs) if len(s) >= READ_LENGTH]
    for j in range(N_RANDOM):
        i = rng.choice(long_ids)
        s = rng.randrange(len(seqs[i]) - READ_LENGTH + 1)
        seq = seqs[i][s:s + READ_LENGTH]
        if rng.random() < 0.5:
            seq = rc(seq)
        seq = add_errors(seq)
        fq.write(f"@random_{names[i]}_{s}\n{seq}\n+\n{'I' * len(seq)}\n")

print(f"mutant reads {n_reads['mutant']}, wt reads {n_reads['wt']}, random reads {N_RANDOM}, out-of-range starts {bad}")
