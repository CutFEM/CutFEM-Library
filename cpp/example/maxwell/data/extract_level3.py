#!/usr/bin/env python3
"""Level 3 (h = pi/96) of the sphere robustness table, from the cluster runs of 2026-10-23.

These runs (cluster, matrices not archived) assembled the pencils with an earlier, compile-time
configured version of the `eigenvalues` driver and used an earlier version of the angle script. Their
per-case summaries are in `level3_cluster/{wave,threefield}_vec.txt` (the last summary block is level 3),
the eigenvalue counts in `level3_cluster/*_inertia_counts.txt`. This script copies the level-3 rows into
`angles_level3_cluster.csv`, in the format of `angles.csv` written by `reproduce.py`, so that all four
columns of the table are traceable to a file. Levels 0-2 of the same files are reproduced by
`reproduce.py angles`.

    python extract_level3.py > angles_level3_cluster.csv
"""
import csv
import math
import sys
from pathlib import Path

RUNS = Path(__file__).resolve().parent / "level3_cluster"
MULT = {"TM1": 3, "TM2": 5, "TE1": 3}
# case id of reproduce.py, summary file, unknowns at level 3, eigenvalue count in (1e-2, 11], count source
CASES = [
    ("ball_cut_wave",       "wave",       1036223, 230, "inertia (exhaustive)"),
    ("ball_cut_threefield", "threefield", 3653778, 3,   "targeted solve, not exhaustive"),
]
K2_EXACT = {"TM1": 6.8646486219, "TM2": 13.6589790768, "TE1": 18.4117366434}

w = csv.writer(sys.stdout, lineterminator="\n")
w.writerow(["case", "level", "h", "ndof", "cluster", "k2_exact", "sin_theta", "best_approximation", "n_eig_in_0.01_11", "n_eig_source"])
for case, run, ndof, count, source in CASES:
    lines = (RUNS / f"{run}_vec.txt").read_text().splitlines()
    blocks = [i for i, l in enumerate(lines) if l.strip().startswith("cluster") and "gap" in l]
    i = blocks[-1]                                   # level 3 is the last summary block
    for k, row in enumerate(lines[i + 1:i + 4]):
        t = row.split()
        d = MULT[t[0]]
        w.writerow([case, 3, f"{math.pi / 96:.10f}", ndof, t[0], f"{K2_EXACT[t[0]]:.10f}", t[2 + d], t[3 + d],
                    count if k == 0 else "", source if k == 0 else ""])
