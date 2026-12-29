#!/usr/bin/env python3
"""Check the loaded Zecha et al. 2018 data against facts stated in the paper's text.

Usage:  python3 -I validate_zecha2018.py halflife.db
Each check prints PASS / FAIL / NOTE. A FAIL means the data or the loader needs a look.
"""
import math
import sqlite3
import statistics
import sys

con = sqlite3.connect(sys.argv[1])
q = lambda sql, *a: con.execute(sql, a).fetchall()
S = "zecha2018_mcp:HeLa"
results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}  {detail}")


def note(msg):
    print(f"NOTE  {msg}")


one = lambda sql, *a: q(sql, *a)[0][0]
M = "FROM measurement WHERE sample_id=?"

# 1. Counts stated in the paper ---------------------------------------------------------------
n = one(f"SELECT COUNT(*) {M}", S)
check("turnover rates for 7,203 protein groups", n == 7203, f"({n})")
ev = one("SELECT SUM(n_evidence) FROM curve_fit")
check("238,489 curve fits after normalisation and filtering", ev == 238489, f"({ev})")
per = dict(q("SELECT replicate, COUNT(DISTINCT measurement_id) FROM curve_fit GROUP BY 1"))
check("5,528 to 6,367 protein groups per culture replicate",
      (min(per.values()), max(per.values())) == (5528, 6367), str(per))
check("5,957 protein groups per replicate on average", round(sum(per.values()) / 4) == 5957)
n3 = one(f"SELECT COUNT(*) {M} AND n_replicates>=3", S)
check("5,596 proteins in at least 3 replicates", n3 == 5596, f"({n3})")
inf = one(f"SELECT COUNT(*) {M} AND half_life_status='half_life_infinite'", S)
check("less than 3% of proteins without a positive half-life", 0 < inf / n < 0.03, f"({inf}, {inf/n:.1%})")
kinds = {}
for mid, c in q("SELECT DISTINCT measurement_id, curve FROM curve_fit"):
    kinds.setdefault(mid, set()).add(c)
syn = sum("synthesis" in v for v in kinds.values())
deg = sum("degradation" in v for v in kinds.values())
both = sum(len(v) == 2 for v in kinds.values())
note(f"groups with synthesis / degradation / both curves: {syn} / {deg} / {both}. The paper's Fig. 3B "
     "gives 6,935 / 6,479 / 6,083, which Table S1 does not reproduce")

# 2. Half-life distribution ---------------------------------------------------------------------
hls = [r[0] for r in q(f"SELECT half_life_hours {M} AND half_life_status='half_life_reported'", S)]
check("median half-life 37.8 h", round(statistics.median(hls), 1) == 37.8, f"({statistics.median(hls):.2f})")
lo = q(f"SELECT gene_symbol_reported, half_life_hours {M} AND half_life_hours>0 ORDER BY 2 LIMIT 1", S)[0]
check("shortest-lived is SIK1, minutes", lo[0] == "SIK1" and lo[1] < 1, str(lo))


# 3. Values quoted for individual proteins ------------------------------------------------------
def hl(acc):
    r = q(f"SELECT half_life_hours {M} AND uniprot_reported=?", S, acc)
    return r[0][0] if r else None


for gene, acc, want in [("CCNB1", "P14635", 3.1), ("RPL32", "P62910", 98.2),
                        ("CHTF8 isoform 1", "P0CG13", None), ("DERPC", "P0CG12", None),
                        ("FAU product FUBI", "P35544", 0.3), ("FAU product S30", "P62861", 52.4)]:
    if want is not None:
        v = hl(acc)
        check(f"{gene} half-life {want} h", v is not None and round(v, 1) == want, f"({v})")
pair = sorted(round(hl(a), 1) for a in ("P0CG12", "P0CG13"))
check("the two CHTF8 products at 5.7 and 117.1 h", abs(pair[0] - 5.7) < 0.05 and abs(pair[1] - 117.1) < 0.1,
      str(pair))
v = hl("O95864")
check("FADS2 lives thousands of hours", v is not None and v > 1000, f"({v})")
v = hl("Q07020")
check("RPL18: 0.13% of molecules degraded per hour", round(100 * math.log(2) / v, 2) == 0.13,
      f"({100 * math.log(2) / v:.3f}%)")

# 4. Re-derive the published rates from the stored curves -------------------------------------------
# Paper: protein value = median of log-transformed rates over the replicates' curves.
ks = {}
for mid, k in q("SELECT measurement_id, k_per_hour FROM curve_fit"):
    ks.setdefault(mid, []).append(math.log(k))
errs = []
for mid, t50, nc, nr in q(f"SELECT measurement_id, label_half_time_hours, n_curves, n_replicates {M}", S):
    errs.append(abs(math.log(2) / math.exp(statistics.median(ks[mid])) - t50) / t50)
check("label half-times re-derived from the curves agree within 0.1% for every protein",
      max(errs) < 1e-3, f"(worst {max(errs):.2e})")
bad = one(f"""SELECT COUNT(*) FROM (SELECT m.n_curves a, m.n_replicates b, COUNT(*) c,
              COUNT(DISTINCT replicate) d FROM measurement m JOIN curve_fit USING(measurement_id)
              WHERE sample_id=? GROUP BY m.measurement_id) WHERE a<>c OR b<>d""", S)
check("published curve and replicate counts match the curves loaded", bad == 0, f"({bad} exceptions)")

# 5. Internal consistency ------------------------------------------------------------------------------
check("a half-life is present exactly when the status says so", one(
    f"SELECT COUNT(*) {M} AND (half_life_hours IS NOT NULL) <> (half_life_status='half_life_reported')", S) == 0)
check("no short-lived call is attributed to this study",
      one(f"SELECT COUNT(*) {M} AND is_short_lived IS NOT NULL", S) == 0)
npts = one("SELECT COUNT(*) FROM timecourse WHERE value_type IN ('label_loss','label_gain')")
check("nine time points for every curve", npts == 9 * one("SELECT COUNT(*) FROM curve_fit"), f"({npts})")

print("\nLoad issues logged (nothing was silently changed):")
for typ, c in q("SELECT issue_type, COUNT(*) FROM load_issue WHERE study_id='zecha2018_mcp' GROUP BY 1 ORDER BY 2 DESC"):
    print(f"   {typ:28s} {c}")

print(f"\n{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)
