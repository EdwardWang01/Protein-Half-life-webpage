#!/usr/bin/env python3
"""Add Zecha et al. 2018 (Mol Cell Proteomics 17:974) pulsed SILAC-TMT data to the half-life DB.

Usage:  python3 -I load_zecha2018.py halflife.db TABLE_S3.xlsx CURVES.csv

Run AFTER load_li2021.py, which rebuilds the database from scratch. This script only adds.

Inputs
    Table S3:   one row per protein group, with the published rates and half-lives (medians across
                four HeLa culture replicates).
    CURVES.csv: written by extract_zecha2018_curves.py from the 104 MB Table S1.

Design rules followed here
    * The published T1/2 (corrected for cell division) is the half-life. The uncorrected T50% is
      stored beside it in label_half_time_hours and never mixed with it.
    * 'inf.' is published data: the label turned over no faster than the cells divided. It gets its
      own status, distinct from both a missing value and quantified_no_half_life.
    * The study reports protein GROUPS. The group is kept whole in accession_group. For joining,
      one accession stands for it: the leading protein's canonical accession if that is in the group,
      otherwise the leading accession as published (then a true isoform-only group).
    * Zecha et al. define no short-lived class, so is_short_lived is NULL, not 0.
    * Anything odd is written to load_issue instead of being silently fixed.
"""
import csv
import math
import re
import sqlite3
import sys

import openpyxl

STUDY_ID = "zecha2018_mcp"
SAMPLE_ID = f"{STUDY_ID}:HeLa"
SHEET = "Properties and functions"
TIMES = [0, 1, 3, 6, 10, 16, 24, 34, 48]
ISOFORM_RE = re.compile(r"^([A-Z0-9]+)-(\d+)$")
ACC_RE = re.compile(r"^[A-Z0-9]{6,10}(-\d+)?$")
COLS = {
    "group_id": "ProteinGroup.id", "group": "UniProt identifier(s)", "gene": "Gene name(s)",
    "contaminant": "Potential contaminant", "npep": "Unique peptides",
    "ncurve": "Valid values for K", "nrep": "Cell culture replicate values for K",
    "K": "K [h-1]", "k": "k [h-1]", "t50": "T50% [h]", "hl": "T1/2 [h]",
}


def base_of(acc):
    m = ISOFORM_RE.match(acc)
    return (m.group(1), int(m.group(2))) if m else (acc, None)


def main(db_path, s3_path, curves_path):
    con = sqlite3.connect(db_path)
    cur = con.cursor()
    if cur.execute("SELECT COUNT(*) FROM study WHERE study_id=?", (STUDY_ID,)).fetchone()[0]:
        sys.exit("Zecha 2018 is already loaded. Rebuild from load_li2021.py first.")

    cur.execute("INSERT INTO study VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", (
        STUDY_ID, "Zecha", 2018, "Molecular & Cellular Proteomics",
        "Peptide Level Turnover Measurements Enable the Study of Proteoform Dynamics",
        "10.1074/mcp.RA118.000583", "PXD008579", "pSILAC",
        "TMT 10-plex, SPS-MS3 (Orbitrap Fusion Lumos)",
        "none: label switch only (light to heavy in two cultures, heavy to light in two)",
        "0,1,3,6,10,16,24,34,48",
        "Steady-state half-life in growing cells: ln(2)/k, where k is the labelling rate K minus the "
        "cell doubling rate of that culture.",
        "First-order labelling kinetics with offset, fitted by nonlinear least squares. Peptide fits "
        "kept if R2 >= 0.8, K 0-5, A 0.67-1.5, B 0-0.3. Protein value = median of log-transformed "
        "values over all synthesis and degradation curves.",
        "Table S3 (protein values) and Table S1 (curves)",
        "Swiss-Prot human with splice variants, 42,145 entries, downloaded 2016-02-01.",
        "Culture doubling times were 26.3-30.9 h. Published 'inf.' half-lives are stored with status "
        "half_life_infinite. The authors warn that proteins turned over within about 1 h are "
        "under-represented.",
    ))
    cur.execute("INSERT INTO sample VALUES (?,?,?,?,?,?,?,?,?,?,?)", (
        SAMPLE_ID, STUDY_ID, "Homo sapiens", 9606, "HeLa", "cervix (adenocarcinoma)", None,
        "female", 1, 1, "steady-state exponential growth; SILAC label switch, 48 h"))

    def issue(acc, typ, detail):
        cur.execute("INSERT INTO load_issue(study_id,sample_id,uniprot_reported,issue_type,detail) "
                    "VALUES (?,?,?,?,?)", (STUDY_ID, SAMPLE_ID, acc, typ, detail))

    proteins = {b: (i, g) for i, b, g in
                cur.execute("SELECT protein_id, uniprot_base, gene_symbol FROM protein")}

    curves = {}
    with open(curves_path, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            curves.setdefault(int(r["group_id"]), []).append(r)

    ws = openpyxl.load_workbook(s3_path, read_only=True, data_only=True)[SHEET]
    rows = ws.iter_rows(values_only=True)
    header = [str(h).strip() if h is not None else "" for h in next(rows)]
    missing = [c for c in COLS.values() if header.count(c) != 1]
    if missing:
        sys.exit(f"[{SHEET}] columns missing or repeated: {missing}")
    ix = {k: header.index(c) for k, c in COLS.items()}

    for row in rows:
        if row[ix["group_id"]] is None:
            continue
        v = {k: row[i] for k, i in ix.items()}
        gid, group = int(v["group_id"]), str(v["group"]).strip()
        members = group.split(";")
        lead_base, _ = base_of(members[0])
        acc = lead_base if lead_base in members else members[0]
        if not ACC_RE.match(acc):
            sys.exit(f"group {gid}: unexpected leading accession {acc!r}")
        base, iso = base_of(acc)
        genes = str(v["gene"] or "").strip()
        genes = "" if genes == "NA" else genes
        gene = genes.split(";")[0] or None

        flags = []
        if iso is not None:
            flags.append("isoform_accession")
        others = sorted({base_of(a)[0] for a in members if not a.startswith("CON__")} - {base})
        if others:
            flags.append("multi_protein_group")
            issue(acc, "multi_protein_group", f"group also contains {';'.join(others)}")
        if v["contaminant"] == "+":
            flags.append("potential_contaminant")
            issue(acc, "potential_contaminant", "marked by the authors as a common contaminant")
        if gene is None:
            flags.append("no_gene_symbol")
            issue(acc, "no_gene_symbol", "blank gene name in Table S3")

        if base not in proteins:
            cur.execute("INSERT INTO protein(uniprot_base,gene_symbol) VALUES (?,?)", (base, gene))
            proteins[base] = (cur.lastrowid, gene)
        pid, known = proteins[base]
        if gene and known and gene != known:
            issue(acc, "gene_symbol_disagreement", f"{base}: '{gene}' here vs '{known}' already loaded")

        if str(v["hl"]).strip() == "inf.":
            hl, status, orig = None, "half_life_infinite", "inf."
        else:
            hl, status = float(v["hl"]), "half_life_reported"
            orig = f"{v['hl']} h"
            if not (math.isfinite(hl) and hl > 0):
                sys.exit(f"group {gid}: unusable half-life {v['hl']!r}")

        cur.execute(
            "INSERT INTO measurement(sample_id,protein_id,uniprot_reported,accession_group,isoform,"
            "gene_symbol_reported,n_peptides,half_life_status,half_life_hours,half_life_original,"
            "label_half_time_hours,n_curves,n_replicates,fit_model,r_squared,is_short_lived,flags) "
            "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,NULL,NULL,?)",
            (SAMPLE_ID, pid, acc, group, iso, genes or None, int(v["npep"]), status, hl, orig,
             float(v["t50"]), int(v["ncurve"]), int(v["nrep"]), "first-order labelling",
             ";".join(flags) or None))
        mid = cur.lastrowid

        mine = curves.pop(gid, None)
        if mine is None:
            sys.exit(f"group {gid} ({acc}) has no curves in {curves_path}")
        cur.executemany("INSERT INTO curve_fit VALUES (?,?,?,?,?,?,?,?)", [
            (mid, c["replicate"], c["curve"], float(c["a"]), float(c["b"]), float(c["k"]),
             float(c["r2"]), int(c["n_evidence"])) for c in mine])
        cur.executemany("INSERT INTO timecourse VALUES (?,?,?,?,?)", [
            (mid, "label_loss" if c["curve"] == "degradation" else "label_gain", t,
             int(c["replicate"][1:]), float(c[f"r{t}h"])) for c in mine for t in TIMES])

    if curves:
        sys.exit(f"{len(curves)} protein groups have curves but no Table S3 row")
    con.commit()
    for t in ("study", "sample", "protein", "measurement", "curve_fit", "timecourse", "load_issue"):
        print(f"{t:12s} {con.execute(f'SELECT COUNT(*) FROM {t}').fetchone()[0]:>8d} rows")
    con.close()


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
