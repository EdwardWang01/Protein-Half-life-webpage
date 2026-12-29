#!/usr/bin/env python3
"""Export compact, web-ready files from halflife.db for the explorer page.

Usage:  python3 -I export_web.py halflife.db OUT_DIR

Writes
    OUT_DIR/measurements.csv   one row per protein x cell line (36,021 rows)
    OUT_DIR/tc/NN.json         time courses, split into SHARDS files: [[id, v1..v16], ...]

The page needs every measurement to draw the table, but only one protein's time courses at a
time, so shipping all 36,021 of them up front cost 3 MB for the four curves actually on screen.
They are split by a hash of the protein's base accession; the page fetches one shard when a
protein is selected. Isoforms hash with their canonical accession, so they land in the same
shard and a protein never needs two.

Only the columns the page uses are written. Time-course values are
  * 'norm_rel_abundance' (Table S2, as published) for proteins that have a half-life, and
  * Table S1 signal divided by the mean 0 h signal for proteins that do not.
Both are "fraction of the 0 h signal remaining". Table S2 values additionally carry the authors'
long-lived-protein normalisation, so the two sources are close but not identical.
"""
import csv
import json
import os
import re
import sqlite3
import sys

SHARDS = 32
ISOFORM = re.compile(r"-\d+$")


def shard_of(base):
    """FNV-1a over the base accession. app.js implements the identical function; if you
    change this, change it there too or the page will fetch the wrong file."""
    h = 2166136261
    for ch in base:
        h ^= ord(ch)
        h = (h * 16777619) & 0xFFFFFFFF
    return h % SHARDS


db_path, out_dir = sys.argv[1], sys.argv[2]
os.makedirs(out_dir, exist_ok=True)
con = sqlite3.connect(db_path)

MODEL = {"non-linear model": "nonlinear", "linear model": "linear", "manual inspection": "manual", None: ""}

meas = con.execute("""
    SELECT m.measurement_id, COALESCE(m.gene_symbol_reported,''), m.uniprot_reported, sa.cell_line,
           m.half_life_hours, m.r_squared, m.fit_model, m.is_short_lived, m.n_peptides,
           m.half_life_status
    FROM measurement m JOIN sample sa USING(sample_id)
    ORDER BY m.measurement_id""").fetchall()

# group time-course values per measurement, ordered by time then replicate
tc = {}
for mid, vt, t, rep, v in con.execute("""
        SELECT measurement_id, value_type, timepoint_hours, replicate_index, value
        FROM timecourse ORDER BY measurement_id, value_type, timepoint_hours, replicate_index"""):
    tc.setdefault(mid, {}).setdefault(vt, []).append((t, v))

TP = [0, 0, 0, 0, 1, 1, 2, 2, 4, 4, 6, 6, 8, 8, 8, 8]
records, rows = [], []
for mid, gene, acc, line, hl, r2, model, sl, npep, status in meas:
    assert "," not in gene and '"' not in gene and "," not in acc, (gene, acc)
    if status == "half_life_reported":
        series = tc[mid]["norm_rel_abundance"]
        vals = [v for _, v in series]
    else:
        series = tc[mid]["sn_sum100"]
        raw = [v for _, v in series]
        zero = [v for (t, v) in series if t == 0 and v is not None]
        m0 = sum(zero) / len(zero) if zero else 0
        vals = [None if (v is None or m0 <= 0) else v / m0 for v in raw]
    assert [t for t, _ in series] == TP, mid
    v0 = [v for t, v in zip(TP, vals) if t == 0 and v is not None]
    v8 = [v for t, v in zip(TP, vals) if t == 8 and v is not None]
    rem8 = (sum(v8) / len(v8)) / (sum(v0) / len(v0)) if v0 and v8 and sum(v0) > 0 else None
    rows.append([
        mid, gene, acc, line,
        "" if hl is None else f"{hl:g}",
        "" if r2 is None else f"{r2:g}",
        MODEL[model], sl, "" if npep is None else npep,
        "" if rem8 is None else f"{rem8:.3f}",
    ])
    records.append((acc, [mid] + [None if v is None else round(v, 2) for v in vals]))

with open(os.path.join(out_dir, "measurements.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["id", "gene", "acc", "line", "hl", "r2", "model", "sl", "npep", "rem8"])
    w.writerows(rows)

buckets = [[] for _ in range(SHARDS)]
for acc, rec in records:
    buckets[shard_of(ISOFORM.sub("", acc))].append(rec)

tc_dir = os.path.join(out_dir, "tc")
os.makedirs(tc_dir, exist_ok=True)
for i, recs in enumerate(buckets):
    with open(os.path.join(tc_dir, f"{i:02d}.json"), "w", encoding="utf-8") as f:
        f.write("[\n")
        f.write(",\n".join(json.dumps(r, separators=(",", ":")) for r in recs))
        f.write("\n]\n")

sizes = [os.path.getsize(os.path.join(tc_dir, f"{i:02d}.json")) for i in range(SHARDS)]
csv_size = os.path.getsize(os.path.join(out_dir, "measurements.csv"))
print(f"measurements.csv     {csv_size/1e6:6.2f} MB")
print(f"tc/ {SHARDS} shards      {sum(sizes)/1e6:6.2f} MB total, "
      f"{min(sizes)/1024:.0f}-{max(sizes)/1024:.0f} KB each")
print(len(rows), "measurements;", len(records), "time-course records")
