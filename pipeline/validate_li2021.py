#!/usr/bin/env python3
"""Check the loaded Li et al. 2021 data against facts stated in the paper's text.

Usage:  python3 -I validate_li2021.py halflife.db
Each check prints PASS / FAIL / NOTE. A FAIL means the data or the loader needs a look.
"""
import sqlite3
import sys

import numpy as np

con = sqlite3.connect(sys.argv[1])
# The database can hold other studies. These temporary views shadow the real tables, so every
# query below sees only Li et al. and the checks mean the same however many studies are loaded.
con.executescript("""
    CREATE TEMP VIEW measurement AS SELECT * FROM main.measurement
        WHERE sample_id LIKE 'li2021_molcell:%';
    CREATE TEMP VIEW protein AS SELECT * FROM main.protein
        WHERE protein_id IN (SELECT protein_id FROM main.measurement
                             WHERE sample_id LIKE 'li2021_molcell:%');
    CREATE TEMP VIEW load_issue AS SELECT * FROM main.load_issue WHERE study_id='li2021_molcell';
""")
q = lambda sql, *a: con.execute(sql, a).fetchall()
results = []


def check(name, ok, detail=""):
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name}  {detail}")


def note(msg):
    print(f"NOTE  {msg}")


S = "li2021_molcell:"
LINES = ["U2OS", "HEK293T", "HCT116", "RPE1"]

# 1. Row counts: S1/S2 sheet sizes seen when the files were first inspected --------------
exp_s1 = {"U2OS": 9081, "HEK293T": 9193, "HCT116": 8986, "RPE1": 8761}
exp_s2 = {"U2OS": 1428, "HEK293T": 1434, "HCT116": 1904, "RPE1": 1652}
for cl in LINES:
    n_all = q("SELECT COUNT(*) FROM measurement WHERE sample_id=?", S + cl)[0][0]
    n_hl = q("SELECT COUNT(*) FROM measurement WHERE sample_id=? AND half_life_status='half_life_reported'",
             S + cl)[0][0]
    check(f"{cl}: all S1 rows loaded", n_all == exp_s1[cl], f"({n_all}/{exp_s1[cl]})")
    check(f"{cl}: all S2 half-lives attached", n_hl == exp_s2[cl], f"({n_hl}/{exp_s2[cl]})")

# 2. Short-lived counts. Paper: 'between 403 and 508 short-lived proteins in each cell line' ---
sl = {cl: q("SELECT COUNT(*) FROM measurement WHERE sample_id=? AND is_short_lived=1", S + cl)[0][0]
      for cl in LINES}
check("short-lived per line within paper's 403-508 range",
      min(sl.values()) == 403 and max(sl.values()) == 508, str(sl))
# Paper: 1,914 short-lived events (1862+39+13) minus ECM exclusions (16+19+42+47=124) = 1,790
check("total short-lived events = 1,914 - 124 ECM = 1,790", sum(sl.values()) == 1790, f"({sum(sl.values())})")

# 3. 'In total, 1,017 proteins were short-lived' -- which identifier gives 1,017? -------------
by_base = q("SELECT COUNT(DISTINCT protein_id) FROM measurement WHERE is_short_lived=1")[0][0]
by_acc = q("SELECT COUNT(DISTINCT uniprot_reported) FROM measurement WHERE is_short_lived=1")[0][0]
by_gene = q("SELECT COUNT(DISTINCT gene_symbol_reported) FROM measurement WHERE is_short_lived=1")[0][0]
note(f"union of short-lived proteins: {by_base} by base UniProt, {by_acc} by reported accession, "
     f"{by_gene} by gene symbol (paper: 1,017)")
check("union of short-lived matches paper's 1,017 under at least one identifier",
      1017 in (by_base, by_acc, by_gene))
n4 = q("""SELECT COUNT(*) FROM (SELECT protein_id FROM measurement WHERE is_short_lived=1
          GROUP BY protein_id HAVING COUNT(DISTINCT sample_id)=4)""")[0][0]
note(f"short-lived in all four lines: {n4} by base UniProt (paper: 90)")

# 4. 'quantified a total of 11,747 proteins' -----------------------------------------------
q_acc = q("SELECT COUNT(DISTINCT uniprot_reported) FROM measurement")[0][0]
q_base = q("SELECT COUNT(*) FROM protein")[0][0]
note(f"quantified in any line: {q_acc} by reported accession, {q_base} by base accession (paper: 11,747)")

# 5. Internal consistency of the study's own definitions -------------------------------------
bad = q("""SELECT COUNT(*) FROM measurement WHERE half_life_status='half_life_reported'
           AND NOT ((half_life_hours<=8 AND r_squared>=0.8) = (is_short_lived=1))""")[0][0]
check("is_short_lived <=> (half-life <= 8 h and R2 >= 0.8) for every reported row", bad == 0,
      f"({bad} exceptions)")
mn, mx = q("SELECT MIN(half_life_hours),MAX(half_life_hours) FROM measurement")[0]
check("half-lives span ~0.2 to ~34 h (paper: 20 min to 34 h)", 0.15 < mn < 0.4 and 33 < mx < 35,
      f"(min {mn}, max {mx})")
check("no non-positive or null half-life among reported rows",
      q("""SELECT COUNT(*) FROM measurement WHERE half_life_status='half_life_reported'
           AND (half_life_hours IS NULL OR half_life_hours<=0)""")[0][0] == 0)
check("every 'quantified_no_half_life' row has no half-life",
      q("""SELECT COUNT(*) FROM measurement WHERE half_life_status='quantified_no_half_life'
           AND half_life_hours IS NOT NULL""")[0][0] == 0)

# 6. Spot checks against specific values quoted in the paper ---------------------------------
def hl(gene, cl):
    r = q("""SELECT half_life_hours FROM measurement WHERE sample_id=? AND gene_symbol_reported=?
             AND half_life_status='half_life_reported'""", S + cl, gene)
    return r[0][0] if r else None


for cl in LINES:
    v = hl("GMNN", cl)
    check(f"Geminin (GMNN) half-life 3-4 h in {cl} (paper)", v is not None and 2.5 <= v <= 4.5, f"({v})")
for cl, expect in [("U2OS", 0.3), ("HEK293T", 0.3), ("HCT116", 0.3)]:
    v = hl("PRELID3B", cl)
    check(f"PRELID3B ~0.3 h in {cl} (paper: ~0.3 h)", v is not None and abs(v - expect) < 0.1, f"({v})")
check("PRELID3B not quantified in RPE1 (paper)",
      q("SELECT COUNT(*) FROM measurement WHERE sample_id=? AND gene_symbol_reported='PRELID3B'",
        S + "RPE1")[0][0] == 0)
v = hl("PRELID1", "RPE1")
check("PRELID1 ~0.6 h in RPE1 (paper: 0.6 h)", v is not None and abs(v - 0.6) < 0.15, f"({v})")
v = hl("ATRX", "U2OS")
check("ATRX in U2OS 2.1 h (paper)", v is not None and abs(v - 2.1) < 0.2, f"({v})")
v = hl("GMDS", "HCT116")
check("GMDS in HCT116 0.9 h (paper)", v is not None and abs(v - 0.9) < 0.2, f"({v})")
def ratio_8_over_0(gene, cl):
    """Mean S1 signal at 8 h divided by mean at 0 h. Works even when no half-life was reported."""
    r = q("""SELECT
               (SELECT AVG(value) FROM timecourse t WHERE t.measurement_id=m.measurement_id
                  AND value_type='sn_sum100' AND timepoint_hours=8) /
               (SELECT AVG(value) FROM timecourse t WHERE t.measurement_id=m.measurement_id
                  AND value_type='sn_sum100' AND timepoint_hours=0), m.half_life_status
             FROM measurement m WHERE m.sample_id=? AND m.gene_symbol_reported=?""", S + cl, gene)
    return r[0] if r else (None, None)


# Paper: TP53 is short-lived in U2OS/HCT116, stabilised in HEK293T, and not identified in RPE1.
# Table S2 only lists proteins with a fitted half-life, so a stabilised protein is expected to be
# present in S1 but ABSENT from S2 -- that is what 'quantified_no_half_life' is for.
tp = {cl: ratio_8_over_0("TP53", cl) for cl in LINES}
note(f"TP53 (8h signal / 0h signal, status): {tp}")
check("TP53 in RPE1 not quantified (paper)", tp["RPE1"] == (None, None))
check("TP53 in HEK293T quantified but has no half-life (stabilised; S2 omits it)",
      tp["HEK293T"][1] == "quantified_no_half_life")
check("TP53 retains far more signal at 8 h in HEK293T than in U2OS/HCT116 (paper: stabilised)",
      all(tp[c][0] is not None for c in ("U2OS", "HCT116", "HEK293T"))
      and tp["HEK293T"][0] > 2 * max(tp["U2OS"][0], tp["HCT116"][0]),
      f"(ratios: HEK293T {tp['HEK293T'][0]:.2f} vs U2OS {tp['U2OS'][0]:.2f}, HCT116 {tp['HCT116'][0]:.2f})")

# 7. Re-derive linear-model half-lives from the stored time courses ---------------------------
# Paper: linear model = regression of ln(scaled abundance) on time; half-life = ln2 / rate constant.
rows = q("""SELECT m.measurement_id, m.half_life_hours FROM measurement m
            WHERE m.fit_model='linear model'""")
errs, skipped = [], 0
for mid, reported in rows:
    tc = q("""SELECT timepoint_hours, value FROM timecourse
              WHERE measurement_id=? AND value_type='norm_rel_abundance'""", mid)
    t = np.array([a for a, b in tc if b is not None and b > 0], float)
    y = np.log(np.array([b for a, b in tc if b is not None and b > 0], float))
    if len(t) < 8:
        skipped += 1
        continue
    slope = np.polyfit(t, y, 1)[0]
    if slope >= 0:
        skipped += 1
        continue
    errs.append(abs(np.log(2) / -slope - reported) / reported)
errs = np.array(errs)
note(f"linear-model rows: {len(rows)}; refit {len(errs)}, skipped {skipped}")
check("re-derived linear half-lives agree with published (median relative error < 5%)",
      len(errs) > 0 and np.median(errs) < 0.05, f"(median error {np.median(errs):.3%}, "
      f"{(errs < 0.10).mean():.1%} within 10%)")

# 8. Load issues summary ------------------------------------------------------------------------
print("\nLoad issues logged (nothing was silently changed):")
for typ, n in q("SELECT issue_type, COUNT(*) FROM load_issue GROUP BY 1 ORDER BY 2 DESC"):
    print(f"   {typ:28s} {n}")
iso = q("SELECT COUNT(*) FROM measurement WHERE isoform IS NOT NULL")[0][0]
print(f"   isoform-style accessions kept as reported: {iso}")

print(f"\n{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
