#!/usr/bin/env python3
"""Load Li et al. 2021 (Mol Cell 81:4722) cycloheximide-chase data into the half-life DB.

Usage (paths are arguments so this script never reads from the data folder itself):
    python3 -I load_li2021.py SCHEMA.sql TABLE_S1.xlsx TABLE_S2.xlsx OUT.db

Inputs
    Table S1: all protein quantifications, one sheet per cell line.
    Table S2: half-lives, one sheet per cell line (only proteins with a fitted half-life).

Design rules followed here
    * Every S1 protein becomes a measurement row. If it also appears in S2 it gets a half-life;
      otherwise status = 'quantified_no_half_life' (NOT missing data, NOT "long-lived").
    * Reported accessions are kept exactly as published; a canonical base accession (isoform
      suffix removed) is stored separately so studies can be joined.
    * Column headers are checked, never assumed. The script stops if they are not as expected.
    * Anything odd is written to load_issue instead of being silently fixed.
"""
import os
import re
import sqlite3
import sys

import pandas as pd

STUDY_ID = "li2021_molcell"
CELL_LINES = {
    # Cell-line facts are from the paper's "Experimental model" section and Key Resources table.
    "U2OS":    dict(atcc="HTB-96",  tissue="bone (osteosarcoma)",             sex="female", cancer=1),
    "HEK293T": dict(atcc="CRL-3216", tissue="embryonic kidney",               sex="female", cancer=0),
    "HCT116":  dict(atcc="CCL-247", tissue="colon (colorectal carcinoma)",    sex="male",   cancer=1),
    "RPE1":    dict(atcc="CRL-4000", tissue="retinal pigment epithelium",     sex="female", cancer=0),
}
# 16 TMTpro channels = time points 0 h x4, 1 h x2, 2 h x2, 4 h x2, 6 h x2, 8 h x4 (paper, Methods)
TIMEPOINTS = [0, 0, 0, 0, 1, 1, 2, 2, 4, 4, 6, 6, 8, 8, 8, 8]
EXPECTED_CHX = [f"CHX_{t}" for t in TIMEPOINTS]
ISOFORM_RE = re.compile(r"^([A-Z0-9]+)-(\d+)$")


def replicate_indices(tps):
    seen, out = {}, []
    for t in tps:
        seen[t] = seen.get(t, 0) + 1
        out.append(seen[t])
    return out


REPS = replicate_indices(TIMEPOINTS)


def read_sheet(path, sheet, expect_first, expect_chx_start, expect_tail=None):
    """Read one sheet with header=None so duplicate column names (CHX_0 x4) are not mangled."""
    raw = pd.read_excel(path, sheet_name=sheet, header=None, dtype=object)
    header = [str(h).strip() for h in raw.iloc[0].tolist()]
    n_first = len(expect_first)
    if header[:n_first] != expect_first:
        sys.exit(f"[{sheet}] unexpected first columns {header[:n_first]} (wanted {expect_first})")
    chx = header[expect_chx_start:expect_chx_start + 16]
    if chx != EXPECTED_CHX:
        sys.exit(f"[{sheet}] unexpected time-point columns: {chx}")
    if expect_tail is not None:
        tail = header[expect_chx_start + 16:]
        if tail != expect_tail:
            sys.exit(f"[{sheet}] unexpected trailing columns {tail} (wanted {expect_tail})")
    body = raw.iloc[1:].reset_index(drop=True)
    return body


def clean_text(x):
    if x is None or (isinstance(x, float) and pd.isna(x)):
        return None
    s = str(x).strip()
    return s or None


def to_float(x):
    if x is None or (isinstance(x, float) and pd.isna(x)):
        return None
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def split_accession(acc):
    m = ISOFORM_RE.match(acc)
    return (m.group(1), int(m.group(2))) if m else (acc, None)


def main(schema_path, s1_path, s2_path, out_db):
    if os.path.exists(out_db):
        os.remove(out_db)  # rebuild from scratch each run so the DB always matches the inputs
    con = sqlite3.connect(out_db)
    con.executescript(open(schema_path, encoding="utf-8").read())
    cur = con.cursor()

    cur.execute(
        "INSERT INTO study VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        (
            STUDY_ID, "Li", 2021, "Molecular Cell",
            "Proteome-wide mapping of short-lived proteins in human cells",
            "10.1016/j.molcel.2021.09.015", "PXD024513",
            "cycloheximide_chase",
            "TMTpro 16-plex, FAIMS, RTS-SPS-MS3 (Orbitrap Eclipse)",
            "50 ug/ml cycloheximide, cells at ~80% confluence",
            "0,1,2,4,6,8",
            "Apparent half-life of the WHOLE protein pool under translational arrest "
            "(not turnover of newly made protein, not steady-state turnover).",
            "First-order decay. Proteins with >30% loss at 8 h: non-linear fit with an asymptote "
            "(R function nls); otherwise linear fit of ln(abundance); a few recovered by manual "
            "inspection (first two time points). Short-lived = half-life <= 8 h and R2 > 0.8.",
            "Table S1 (all quantifications) and Table S2 (half-lives)",
            "Authors searched UniProt human entries downloaded 2020-02-15; accessions may since "
            "have been merged or retired.",
            "Table S2 contains only proteins with >15% loss at 8 h and R2 > 0.8; ECM proteins "
            "were removed from the short-lived lists by the authors. Half-lives >8 h (up to ~34 h) "
            "are flagged by the authors as less reliable under cycloheximide.",
        ),
    )

    protein_ids, protein_gene = {}, {}

    def get_protein(base, gene, sample_id, reported):
        if base in protein_ids:
            old = protein_gene.get(base)
            if gene and old and gene != old:
                cur.execute(
                    "INSERT INTO load_issue(study_id,sample_id,uniprot_reported,issue_type,detail) "
                    "VALUES (?,?,?,?,?)",
                    (STUDY_ID, sample_id, reported, "gene_symbol_disagreement",
                     f"{base}: '{gene}' here vs '{old}' first seen"),
                )
            if gene and not old:
                protein_gene[base] = gene
                cur.execute("UPDATE protein SET gene_symbol=? WHERE protein_id=?",
                            (gene, protein_ids[base]))
            return protein_ids[base]
        cur.execute("INSERT INTO protein(uniprot_base,gene_symbol) VALUES (?,?)", (base, gene))
        protein_ids[base] = cur.lastrowid
        protein_gene[base] = gene
        return protein_ids[base]

    for cl, meta in CELL_LINES.items():
        sample_id = f"{STUDY_ID}:{cl}"
        cur.execute(
            "INSERT INTO sample VALUES (?,?,?,?,?,?,?,?,?,?,?)",
            (sample_id, STUDY_ID, "Homo sapiens", 9606, cl, meta["tissue"], meta["atcc"],
             meta["sex"], meta["cancer"], 1, "untreated at t=0; cycloheximide chase to 8 h"),
        )

        s1 = read_sheet(s1_path, cl, ["Protein Id", "Gene Symbol", "Number of peptides"], 3)
        s2 = read_sheet(s2_path, cl, ["Uniprot ID", "Gene symbol"], 2,
                        ["Model", "Half-life", "R2", "Short-lived"])

        # ---- S2 lookup keyed by reported accession ---------------------------------
        s2_by_acc = {}
        for _, r in s2.iterrows():
            acc = clean_text(r.iloc[0])
            if acc in s2_by_acc:
                sys.exit(f"[{cl}] duplicate accession in S2: {acc}")
            s2_by_acc[acc] = r
        s1_accs = set()

        bases_seen = {}
        for _, r in s1.iterrows():
            acc = clean_text(r.iloc[0])
            gene = clean_text(r.iloc[1])
            npep = r.iloc[2]
            if acc is None:
                cur.execute(
                    "INSERT INTO load_issue(study_id,sample_id,issue_type,detail) VALUES (?,?,?,?)",
                    (STUDY_ID, sample_id, "missing_accession", "S1 row with no Protein Id; skipped"))
                continue
            if acc in s1_accs:
                sys.exit(f"[{cl}] duplicate accession in S1: {acc}")
            s1_accs.add(acc)
            base, iso = split_accession(acc)
            pid = get_protein(base, gene, sample_id, acc)

            flags = []
            if iso is not None:
                flags.append("isoform_accession")
            if gene is None:
                flags.append("no_gene_symbol")
                cur.execute(
                    "INSERT INTO load_issue(study_id,sample_id,uniprot_reported,issue_type,detail) "
                    "VALUES (?,?,?,?,?)",
                    (STUDY_ID, sample_id, acc, "no_gene_symbol", "blank gene symbol in S1"))
            if base in bases_seen:
                flags.append("shares_base_accession")
                cur.execute(
                    "INSERT INTO load_issue(study_id,sample_id,uniprot_reported,issue_type,detail) "
                    "VALUES (?,?,?,?,?)",
                    (STUDY_ID, sample_id, acc, "shares_base_accession",
                     f"{acc} and {bases_seen[base]} are both quantified (same base {base})"))
                flags.append(f"see:{bases_seen[base]}")
            bases_seen.setdefault(base, acc)

            hit = s2_by_acc.get(acc)
            if hit is not None:
                hl = to_float(hit.iloc[19])
                r2 = to_float(hit.iloc[20])
                model = clean_text(hit.iloc[18])
                sl = 1 if clean_text(hit.iloc[21]) == "short-lived" else 0
                status = "half_life_reported"
                hl_orig = None if hl is None else f"{hl} h"
            else:
                hl = r2 = model = None
                sl, status, hl_orig = 0, "quantified_no_half_life", None

            cur.execute(
                "INSERT INTO measurement(sample_id,protein_id,uniprot_reported,isoform,"
                "gene_symbol_reported,n_peptides,half_life_status,half_life_hours,half_life_original,"
                "fit_model,r_squared,is_short_lived,flags) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
                (sample_id, pid, acc, iso, gene,
                 None if pd.isna(npep) else int(npep), status, hl, hl_orig, model, r2, sl,
                 ";".join(flags) or None))
            mid = cur.lastrowid

            rows = []
            for i in range(16):
                v = to_float(r.iloc[3 + i])
                rows.append((mid, "sn_sum100", TIMEPOINTS[i], REPS[i], v))
            if hit is not None:
                for i in range(16):
                    v = to_float(hit.iloc[2 + i])
                    rows.append((mid, "norm_rel_abundance", TIMEPOINTS[i], REPS[i], v))
            cur.executemany("INSERT INTO timecourse VALUES (?,?,?,?,?)", rows)

        orphans = set(s2_by_acc) - s1_accs
        if orphans:
            cur.execute(
                "INSERT INTO load_issue(study_id,sample_id,issue_type,detail) VALUES (?,?,?,?)",
                (STUDY_ID, sample_id, "s2_not_in_s1",
                 f"{len(orphans)} S2 accessions absent from S1, NOT loaded: {sorted(orphans)[:10]}"))
            print(f"WARNING [{cl}]: {len(orphans)} S2 accessions not in S1; not loaded")

    con.commit()
    for t in ("study", "sample", "protein", "measurement", "timecourse", "load_issue"):
        n = con.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0]
        print(f"{t:12s} {n:>8d} rows")
    con.close()


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(*sys.argv[1:])
