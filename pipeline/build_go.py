#!/usr/bin/env python3
"""Build data/go.json: Gene Ontology term memberships for the proteins in the database.

Usage:
    python3 -I build_go.py halflife.db go-basic.obo goa_human.gaf.gz OUT_DIR

Inputs (download these yourself; see pipeline/source/SOURCE.md)
    go-basic.obo       https://current.geneontology.org/ontology/go-basic.obo
    goa_human.gaf.gz   https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN/goa_human.gaf.gz

What this does
    * Reads the ontology for term names and the is_a / part_of hierarchy.
    * Reads the annotation file, skipping NOT-qualified annotations (those state that a
      protein does NOT have a function, and treating them as membership would be wrong).
    * Propagates each annotation up the hierarchy. GO's true-path rule means a protein
      annotated to "mitotic cell cycle" is also a member of "cell cycle"; without this,
      broad terms would look almost empty.
    * Keeps only terms whose membership is big enough to be worth plotting and small enough to
      be specific in AT LEAST ONE study. The page plots one study at a time, so the limits are
      applied per study: counting the studies together would drop terms that suit either curve.

Output is one JSON object:
    accs    canonical UniProt accessions, in index order
    terms_delta  [id, name, aspect, [members]], where members are ascending indices into accs, each
            stored as the difference from the one before (the first as is). That compresses far
            better than the indices themselves; app.js adds them back up on load.
            Named apart from the older plain-index `terms`, so a cached app.js paired with a newer
            file fails visibly instead of marking the wrong proteins.
"""
import gzip
import json
import os
import sqlite3
import sys

MIN_MEMBERS = 20    # below this, the highlight is just noise on a 1,900-point curve
MAX_MEMBERS = 600   # above this, the term says little about any individual protein
ASPECT = {"P": "biological process", "F": "molecular function", "C": "cellular component"}


def parse_obo(path):
    """Return (name, namespace, parents, alt_to_main). Obsolete terms are dropped."""
    name, ns, parents, alt = {}, {}, {}, {}
    cur = None
    obsolete = set()
    with open(path, encoding="utf-8") as fh:
        in_term = False
        for ln in fh:
            ln = ln.rstrip("\n")
            if ln == "[Term]":
                in_term, cur = True, None
                continue
            if ln.startswith("["):          # [Typedef] and anything else
                in_term, cur = False, None
                continue
            if not in_term or not ln:
                continue
            key, _, val = ln.partition(": ")
            if key == "id":
                cur = val
                parents.setdefault(cur, set())
            elif cur is None:
                continue
            elif key == "name":
                name[cur] = val
            elif key == "namespace":
                ns[cur] = val
            elif key == "alt_id":
                alt[val] = cur
            elif key == "is_obsolete" and val == "true":
                obsolete.add(cur)
            elif key == "is_a":
                parents[cur].add(val.split(" ! ")[0].strip())
            elif key == "relationship" and val.startswith("part_of "):
                parents[cur].add(val.split()[1])
    for t in obsolete:
        name.pop(t, None), ns.pop(t, None), parents.pop(t, None)
    for t, ps in parents.items():
        ps.intersection_update(parents)   # drop edges to obsolete or unknown terms
    return name, ns, parents, alt


def ancestors_of(term, parents, cache):
    """All ancestors of a term, including itself. Iterative: the graph is deep."""
    if term in cache:
        return cache[term]
    out, stack, seen = set(), [term], {term}
    while stack:
        t = stack.pop()
        out.add(t)
        if t in cache:
            out |= cache[t]
            continue
        for p in parents.get(t, ()):
            if p not in seen:
                seen.add(p)
                stack.append(p)
    cache[term] = out
    return out


def deltas(indices):
    assert indices == sorted(indices)
    return [b - a for a, b in zip([0] + indices, indices)]


def main(db_path, obo_path, gaf_path, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    name, ns, parents, alt = parse_obo(obo_path)
    print(f"ontology: {len(name)} current terms")

    con = sqlite3.connect(db_path)
    n_all = con.execute("SELECT COUNT(*) FROM protein").fetchone()[0]
    # Only proteins with a fitted half-life can appear on the ranked curve, so only they are
    # worth carrying. Including the rest tripled the file for members that can never be drawn.
    wanted = {}          # base accession -> index
    for (acc,) in con.execute(
            """SELECT DISTINCT p.uniprot_base FROM measurement m JOIN protein p USING(protein_id)
               WHERE m.half_life_status='half_life_reported' ORDER BY p.uniprot_base"""):
        wanted[acc] = len(wanted)
    per_study = {}       # study -> base accessions with a fitted half-life in it
    for study, acc in con.execute(
            """SELECT DISTINCT s.study_id, p.uniprot_base FROM measurement m JOIN protein p USING(protein_id)
               JOIN sample s USING(sample_id) WHERE m.half_life_status='half_life_reported'"""):
        per_study.setdefault(study, set()).add(acc)
    con.close()
    print(f"database: {n_all} proteins, {len(wanted)} with at least one fitted half-life")

    direct = {}
    kept = skipped_not = unknown_term = 0
    with gzip.open(gaf_path, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("!"):
                continue
            c = ln.split("\t")
            if len(c) < 9 or c[0] != "UniProtKB":
                continue
            if "NOT" in c[3].split("|"):
                skipped_not += 1
                continue
            acc = c[1].split("-")[0]
            if acc not in wanted:
                continue
            term = alt.get(c[4], c[4])
            if term not in parents:
                unknown_term += 1
                continue
            direct.setdefault(acc, set()).add(term)
            kept += 1
    print(f"annotations: {kept} kept, {skipped_not} NOT-qualified skipped, "
          f"{unknown_term} to obsolete/unknown terms skipped")
    print(f"annotated proteins in this dataset: {len(direct)}")

    cache = {}
    members = {}
    for acc, terms in direct.items():
        full = set()
        for t in terms:
            full |= ancestors_of(t, parents, cache)
        for t in full:
            members.setdefault(t, []).append(acc)

    # Size the terms by how many PLOTTED proteins they hold: a term is only useful here if
    # enough of its members actually appear on the curve.
    out_terms = []
    for t, accs in members.items():
        if any(MIN_MEMBERS <= len(plotted.intersection(accs)) <= MAX_MEMBERS
               for plotted in per_study.values()):
            out_terms.append((t, name.get(t, t), ns.get(t, ""), sorted(accs)))
    out_terms.sort(key=lambda r: r[1].lower())
    print(f"terms kept ({MIN_MEMBERS}-{MAX_MEMBERS} plotted members): {len(out_terms)}")

    idx = wanted
    payload = {
        "source": {
            "ontology": os.path.basename(obo_path),
            "annotations": os.path.basename(gaf_path),
            "min_members": MIN_MEMBERS,
            "max_members": MAX_MEMBERS,
            "note": "Annotations are propagated up is_a and part_of. NOT-qualified "
                    "annotations are excluded. Member counts shown in the page are "
                    "counted among proteins with a fitted half-life in at least one study. "
                    "The size limits are applied to each study separately.",
        },
        "accs": list(idx.keys()),
        "terms_delta": [[t, nm, {"biological_process": "P", "molecular_function": "F",
                           "cellular_component": "C"}.get(nsp, "?"),
                   deltas([idx[a] for a in accs])] for t, nm, nsp, accs in out_terms],
    }
    path = os.path.join(out_dir, "go.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, separators=(",", ":"))
    total = sum(len(t[3]) for t in payload["terms_delta"])
    print(f"wrote {path}: {os.path.getsize(path)/1e6:.2f} MB, "
          f"{len(payload['terms_delta'])} terms, {total} memberships")


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(*sys.argv[1:])
