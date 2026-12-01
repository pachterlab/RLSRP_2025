"""Summarize the warm-cache `kallisto bus` runs of 04_gpu_cpu_parity.sh (GPU vs CPU, same index and reads).

Reads P/warm_{gpu,cpu}/ (BUS output with --num, so each record's flags field is the read's index within its
FASTQ) and P/warm_{gpu,cpu}.log (/usr/bin/time line "WALL s RSS kB CPU %", plus gpukallisto's timing
report), and P/parity.json. Compares the transcript set assigned to every read and writes the timing and
parity numbers quoted in README.md.

usage: python warm_benchmark.py PARITY_DIR OUT.json
"""
import json
import re
import sys

import numpy as np
import pandas as pd

P, out = sys.argv[1:3]


def load(d):
    with open(f"{d}/output.bus", "rb") as f:
        assert f.read(4) == b"BUS\x00"
        _, _, _, tlen = np.frombuffer(f.read(16), dtype="<u4")
        f.read(int(tlen))
        r = np.fromfile(f, dtype=[("bc", "<u8"), ("umi", "<u8"), ("ec", "<i4"), ("count", "<u4"), ("flags", "<u4"), ("pad", "<u4")])
    ec = {}
    for line in open(f"{d}/matrix.ec"):
        e, t = line.split("\t")
        ec[int(e)] = t.strip()
    df = pd.DataFrame({"bc": r["bc"], "read": r["flags"], "ec": r["ec"]})
    df["tx"] = df.ec.map(ec)
    return df


def time_line(mode):
    txt = open(f"{P}/warm_{mode}.log").read()
    m = re.search(r"WALL (\S+) RSS (\d+) CPU (\d+)%", txt)
    return txt, float(m.group(1)), int(m.group(3))


g, c = load(f"{P}/warm_gpu"), load(f"{P}/warm_cpu")
m = g.merge(c, on=["bc", "read"], how="outer", suffixes=("_gpu", "_cpu"))
log_g, wall_g, cpu_g = time_line("gpu")
_, wall_c, cpu_c = time_line("cpu")
par = json.load(open(f"{P}/parity.json"))
res = {
    "note": f"{P}: kallisto bus -x BULK --num --union -t 32, page cache warm, same index",
    "gpu_pipeline_s": round(float(re.search(r"Pipeline wall-clock:\s+([\d.]+) ms", log_g).group(1)) / 1e3, 2),
    "gpu_setup_s": round(float(re.search(r"Total Setup:\s+([\d.]+) ms", log_g).group(1)) / 1e3, 1),
    "gpu_wall_s": wall_g, "cpu_wall_s": wall_c, "cpu_percent": cpu_c, "gpu_host_cpu_percent": cpu_g,
    "reads": json.load(open(f"{P}/warm_gpu/run_info.json"))["n_processed"],
    "parity_entries_identical": par["entries_identical_reads"], "parity_entries_total": par["entries_union"],
    "parity_reads_differing": int((m.tx_gpu != m.tx_cpu).sum()), "parity_reads_total": int(len(m)),
}
json.dump(res, open(out, "w"), indent=1)
print(json.dumps(res, indent=1))
