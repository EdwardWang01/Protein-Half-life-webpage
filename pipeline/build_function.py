"""Build data/function.json: a short protein name and function blurb per accession.

Usage:
    python3 -I build_function.py data/measurements.csv human_reviewed.tsv OUT_DIR

The accession list comes from the exported measurements, so this runs after export_web.py.
The UniProt TSV is fetched separately (see pipeline/source/SOURCE.md for the query and the
checksum of the copy this build used); it is not committed, because it is 14 MB of which we
keep about a fifth, and UniProt re-releases it every eight weeks.

Only accessions that appear in our data are written out. Blurbs are trimmed to whole
sentences within a character budget: the page shows this beside a decay curve, not as a
substitute for the UniProt entry, which it links to.
"""
import csv
import json
import os
import re
import sys

BUDGET = 260          # characters of blurb, trimmed back to a sentence boundary
HARD_CAP = 320        # never emit more than this, even without a sentence break

# UniProt packs evidence into the text: {ECO:0000269|PubMed:9305847}, (PubMed:9305847),
# (By similarity), (Probable). None of it belongs in a one-line blurb.
RE_ECO = re.compile(r"\s*\{ECO:[^}]*\}")
RE_CITE = re.compile(r"\s*\((?:PubMed|Ref\.)[^)]*\)")
RE_HEDGE = re.compile(r"\s*\((?:By similarity|Probable|Potential)\)", re.I)
RE_WS = re.compile(r"\s+")
RE_DOTS = re.compile(r"\.(?:\s*\.)+")
# A sentence ends at . ? ! not preceded by a lone capital or a known abbreviation.
RE_SENT = re.compile(r"(?<![A-Z])(?<!\be\.g)(?<!\bi\.e)(?<!\bcf)(?<!\bvs)[.?!](?:\s|$)")


def clean(text):
    if not text:
        return ""
    # Several FUNCTION: blocks can be concatenated; the first is the primary one.
    text = text.replace("FUNCTION: ", "\x00").lstrip("\x00")
    text = text.split("\x00")[0]
    text = RE_ECO.sub("", text)
    text = RE_CITE.sub("", text)
    text = RE_HEDGE.sub("", text)
    text = RE_WS.sub(" ", text).strip()
    text = text.replace(" .", ".").replace(" ,", ",")
    # UniProt sometimes closes a sentence before the evidence tag ("...CDC2. {ECO:...}."),
    # so stripping the tag leaves a doubled stop.
    text = RE_DOTS.sub(".", text)
    return text


def trim(text):
    """Cut to whole sentences within BUDGET; fall back to a hard cap with an ellipsis."""
    if len(text) <= BUDGET:
        return text
    ends = [m.end() for m in RE_SENT.finditer(text) if m.end() <= BUDGET + 40]
    if ends:
        return text[:ends[-1]].strip()
    cut = text[:HARD_CAP].rsplit(" ", 1)[0].rstrip(",;:")
    return cut + "\u2026"


def short_name(field):
    """UniProt protein_name is 'Recommended (Alt one) (Alt two)'. Keep the recommended name."""
    if not field:
        return ""
    name = field.split(" (")[0].strip()
    return name


def main(meas_path, tsv_path, out_dir):
    wanted = set()
    with open(meas_path, encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            acc = row["acc"]
            wanted.add(acc)
            wanted.add(acc.split("-")[0])   # isoform rows resolve to the canonical entry
    print(f"{len(wanted)} accessions referenced by the data")

    entries, seen = {}, 0
    with open(tsv_path, encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            acc = row.get("Entry", "").strip()
            if not acc or acc not in wanted:
                continue
            seen += 1
            name = short_name(row.get("Protein names", ""))
            blurb = trim(clean(row.get("Function [CC]", "")))
            if name or blurb:
                entries[acc] = [name, blurb]
    print(f"{seen} matched UniProt entries, {len(entries)} with text")

    with_blurb = sum(1 for v in entries.values() if v[1])
    print(f"{with_blurb} have a function description, {len(entries) - with_blurb} name only")

    out = {
        "source": {
            "database": "UniProtKB/Swiss-Prot",
            "query": "(organism_id:9606) AND (reviewed:true)",
            "fields": "accession, protein_name, cc_function",
            "licence": "CC BY 4.0",
            "note": "Evidence tags and citations stripped; blurbs trimmed to whole sentences.",
        },
        "entries": entries,
    }
    path = os.path.join(out_dir, "function.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, separators=(",", ":"))
    print(f"wrote {path} ({os.path.getsize(path) / 1048576:.2f} MB)")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])
