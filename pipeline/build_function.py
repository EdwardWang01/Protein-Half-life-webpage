"""Build data/fn/NN.json: a short protein name and function blurb per accession.

Usage:
    python3 -I build_function.py data/measurements.csv human_reviewed.tsv OUT_DIR

Split into shards by the same hash export_web.py uses for time courses, so selecting a
protein costs two small fetches instead of 2.4 MB of descriptions the viewer will never read.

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
SHARDS = 32           # must match export_web.py and app.js


def shard_of(base):
    """FNV-1a over the base accession; identical to export_web.py and app.js."""
    h = 2166136261
    for ch in base:
        h ^= ord(ch)
        h = (h * 16777619) & 0xFFFFFFFF
    return h % SHARDS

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
    # Every study's export sits beside measurements.csv and has the same `acc` column.
    zecha = os.path.join(os.path.dirname(meas_path), "zecha2018.csv")
    for path in [meas_path] + ([zecha] if os.path.exists(zecha) else []):
        with open(path, encoding="utf-8", newline="") as fh:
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

    buckets = [{} for _ in range(SHARDS)]
    for acc, val in entries.items():
        buckets[shard_of(acc)][acc] = val

    fn_dir = os.path.join(out_dir, "fn")
    os.makedirs(fn_dir, exist_ok=True)
    for i, bucket in enumerate(buckets):
        path = os.path.join(fn_dir, f"{i:02d}.json")
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(bucket, fh, ensure_ascii=False, separators=(",", ":"))

    sizes = [os.path.getsize(os.path.join(fn_dir, f"{i:02d}.json")) for i in range(SHARDS)]
    print(f"wrote fn/ {SHARDS} shards: {sum(sizes)/1048576:.2f} MB total, "
          f"{min(sizes)/1024:.0f}-{max(sizes)/1024:.0f} KB each")
    # Provenance travels with the data rather than in a header the shards would each repeat.
    with open(os.path.join(fn_dir, "SOURCE.json"), "w", encoding="utf-8") as fh:
        json.dump({
            "database": "UniProtKB/Swiss-Prot",
            "query": "(organism_id:9606) AND (reviewed:true)",
            "fields": "accession, protein_name, cc_function",
            "licence": "CC BY 4.0",
            "note": "Evidence tags and citations stripped; blurbs trimmed to whole sentences.",
            "shards": SHARDS,
        }, fh, indent=2)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])
