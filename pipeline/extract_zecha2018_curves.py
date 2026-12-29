#!/usr/bin/env python3
"""Reduce Zecha et al. 2018 Table S1 (104 MB, one row per peptide evidence) to one row per
protein group x replicate x curve, so the loader does not have to read it on every rebuild.

Usage:  python3 -I extract_zecha2018_curves.py TABLE_S1.xlsx OUT.csv

Kept as published:  A, B, K and R2 of the authors' protein-group curve fit.
Derived here:       the plotted points. Table S1 gives label ratios per peptide evidence, not per
                    protein, so each point is the MEDIAN of that protein group's evidence ratios at
                    that time. These are for drawing only; no rate or half-life is computed from them.
"""
import csv
import statistics
import sys

import openpyxl

SHEET = "Evidence_fit parameter"
TIMES = ["0h", "1h", "3h", "6h", "10h", "16h", "24h", "34h", "48h"]
FIT = ["A.proteinGroup", "B.proteinGroup", "K.proteinGroup", "Rsq.proteinGroup"]
KEY = ["ProteinGroup.id", "Replicate", "Curve"]


def main(xlsx, out):
    wb = openpyxl.load_workbook(xlsx, read_only=True, data_only=True)
    rows = wb[SHEET].iter_rows(values_only=True)
    header = [str(h).strip() if h is not None else "" for h in next(rows)]
    wanted = KEY + FIT + [f"Ratio.{t}" for t in TIMES]
    missing = [c for c in wanted if c not in header]
    if missing:
        sys.exit(f"[{SHEET}] missing columns {missing}")
    ik = [header.index(c) for c in KEY]
    jf = [header.index(c) for c in FIT]
    ir = [header.index(f"Ratio.{t}") for t in TIMES]

    fits, ratios, n = {}, {}, 0
    for r in rows:
        if r[ik[0]] is None:
            continue
        n += 1
        key = (int(r[ik[0]]), r[ik[1]], r[ik[2]])
        fit = tuple(float(r[i]) for i in jf)
        if fits.setdefault(key, fit) != fit:
            sys.exit(f"{key}: protein-group fit differs between evidence rows")
        ratios.setdefault(key, []).append([float(r[i]) for i in ir])

    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["group_id", "replicate", "curve", "a", "b", "k", "r2", "n_evidence"]
                   + [f"r{t}" for t in TIMES])
        for key in sorted(fits):
            pts = [statistics.median(col) for col in zip(*ratios[key])]
            w.writerow([*key, *(f"{v:.10g}" for v in fits[key]), len(ratios[key]),
                        *(f"{v:.5g}" for v in pts)])
    print(f"{n} evidence rows -> {len(fits)} curves")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
