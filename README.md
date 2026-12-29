# Protein half-life explorer

A searchable, filterable web view of proteome-wide protein half-life data, with
the curation pipeline that produces it.

**Live site: https://edwardwang01.github.io/Protein-Half-life-webpage/**

This is the first dataset of a planned unified protein half-life resource.
Published half-life measurements are scattered across individual papers and
their supplementary tables, in different units, from different methods, with
different definitions of what a "half-life" even means. The aim is to bring them
together without flattening those differences away.

It holds two studies so far, shown side by side and never averaged.

Picking the project up after a break: `docs/PROJECT-NOTES.md` has the current
state, the decisions behind it, what is unresolved and what to do next. `CLAUDE.md` lists the handful of things
that are easy to break.

## The data

### Li et al. 2021

Li et al. 2021 (*Molecular Cell*), a cycloheximide-chase experiment in four
human cell lines: **U2OS**, **HEK293T**, **HCT116** and **RPE1**.

Cells were treated with cycloheximide, which stops new protein being made.
Existing protein was then tracked for 8 hours by TMTpro 16-plex mass
spectrometry, and half-lives were fitted to the decline.

| | |
|---|---|
| Protein entries quantified | 11,747 (11,148 by canonical UniProt accession) |
| Measurements (protein × cell line) | 36,021 |
| Fitted half-lives | 6,418 |
| Short-lived entries (≤ 8 h) | 1,017 (1,004 canonical) |
| Short-lived in all four lines | 90 |
| Half-life range | 0.2 – 34 h |

### Zecha et al. 2018

Zecha et al. 2018 (*Molecular & Cellular Proteomics*), a pulsed SILAC experiment
in growing **HeLa** cells. Cells were switched between light and heavy amino acids,
and the loss of old label and gain of new were followed for 48 hours by TMT 10-plex
mass spectrometry, in four cultures.

| | |
|---|---|
| Protein groups | 7,203 (6,689 on a row shared with Li et al.) |
| Half-lives | 7,029 finite, 174 published as infinite |
| Median half-life | 37.8 h |

**The half-life shown is the published `T1/2`**, which has cell division subtracted.
The uncorrected time to replace half the label (`T50%`, median 16.8 h) is given
beside it in the protein panel and is not a half-life in the same sense.

**"∞" is a published result.** The label was replaced no faster than the cells
divided, so nothing was left to attribute to degradation.

**Values rest on very different amounts of evidence.** ACTB is listed at 0.6 h from
two unique peptides and synthesis curves only. It is kept as published; the panel
shows the peptide and curve counts and warns when there are few.

**Do not expect the two studies to agree.** Where both have a value, their rank
correlation is about 0.55 to 0.61, against about 0.76 between Li et al.'s own cell
lines. Method and cell line differ together, so the gap cannot be put down to either.

### Three things to understand before using Li et al.'s numbers

**"No half-life fitted" does not mean "stable".** A protein can be detected with
no half-life reported — because it lost under 15% of its signal in 8 hours,
because the curve fitted poorly (R² ≤ 0.8), or because it was excluded as an
extracellular matrix protein. These rows carry the status
`quantified_no_half_life`, deliberately distinct from both a missing value and a
long half-life. TP53 in HEK293T is the worked example: clearly detected, clearly
stabilised, no half-life.

**Values above 8 hours are extrapolated.** The experiment stops at 8 hours, so a
reported half-life of 17 h comes from fitting a partial decline. The authors
flag these as less reliable.

**These are not steady-state half-lives.** Cycloheximide arrests translation,
which is itself a perturbation. An apparent half-life under translational arrest
is not the same quantity as turnover measured by pulsed SILAC in growing cells.
This is exactly why the schema never averages across studies.

### The selected protein

Selecting a protein — from the table, the search box or a click on the ranked
curve — fills a panel with its decay curve in each cell line, the fit behind
each half-life, and a short description of what the protein does, taken from
UniProt and labelled as such. The description is there for orientation; it is
abridged, and the accession links to the full entry.

Keep the two apart when reading: everything else in that panel was measured by
Li et al., while the description is curated knowledge from elsewhere and says
nothing about turnover.

### What the page lets you change

Deliberately little: a search box, a gene ontology term and an isoform toggle, plus the
ranked curve's own study, curve and axis controls. Both data files can be downloaded from the page,
with their columns explained there.

Earlier versions also had a one-row-per-measurement layout, which ranked both studies'
half-lives in one list, and cell-line buttons, a half-life range, a "Show" status
filter and a cross-cell-line consistency filter. They went because the ranked
curve answers the same questions better, and because the "Show" filter defaulted
to short-lived only — the page opened on 1,017 of its 6,418 fitted half-lives,
and searching a long-lived protein returned nothing at all. **The table now
shows every detected entry by default**, and half-life status is read from the
row, where it is per cell line, rather than filtered on globally.

### The ranked curve

Below the filters, every protein with a fitted half-life appears as one point on
a single curve, ordered shortest to longest, with the 8 h cutoff marked. The
**Curve** menu draws a separate curve for each of the four cell lines, a single
combined curve (median per protein), or one chosen cell line on its own. The
axis can be log or linear.

Note that the curve always shows the whole population, even when the table is
filtered. That is the point of it: somewhere to see where your selection sits.

Two kinds of highlight sit on top of it:

- **Search** marks what you typed in red, labelled, with its percentile spelled
  out — "CCND1: U2OS 0.55 h, shorter-lived than 99% of proteins".
- **A gene ontology term** marks all its members in violet, both as points on the
  curve and as ticks along the axis, and reports the set's median half-life
  against the median of everything plotted. Proteins annotated *RNA catabolic
  process* sit at 23.0 h against 12.9 h overall; *cyclin-dependent protein kinase
  regulator activity* sits at 8.3 h.

Hovering any marked point names the protein, its accession, its cell line and
where it sits in the ranking — "CDK4, 3.9 h, HCT116, shorter-lived than 85% of
HCT116 proteins". Unmarked points do not respond; hit-testing 1,900 of them
would be noise rather than help.

**Clicking a marked point searches for that protein**, which filters the table
to it and loads its decay curves in the panel below. The search box is the only
place "which protein" lives, so a click writes there rather than introducing a
second kind of selection that could disagree with it.

Choosing a gene ontology term also **filters the table** to that term's members,
so the set can be read as a list and copied, not only seen as a shape.

GO annotations are propagated up `is_a` and `part_of`, so a protein annotated to
*mitotic cell cycle* also counts under *cell cycle*. `NOT`-qualified annotations
are excluded. Only terms with 20 to 600 members that have a fitted half-life, in at
least one of the two studies, are offered: fewer than 20 is noise on a 1,900-point curve, and more
than 600 says little about any individual protein.

### Isoforms

Accessions such as `P01106-2` are specific isoforms, and the paper shows isoforms
can differ in stability — in HEK293T, ZNF451 is 26.9 h for the canonical entry
and 1.1 h for isoform 4. They are kept as separate entries. 5,060 measurements
use isoform-style accessions, and in 423 cases a canonical entry and an isoform
of the same protein are both quantified in the same cell line. The site has a
"Hide isoform entries" filter; the database flags these rows.

## Repository layout

```
index.html              the page
style.css
app.js                  filtering, sorting, ranked curve, decay curves
data/
  measurements.csv      Li 2021: 36,021 rows, one per protein × cell line
  zecha2018.csv         Zecha 2018: 7,203 rows, one per protein group
  go.json               3,065 gene ontology terms and their members, lazily loaded
  tc/00..31.json        Li: 16 time-course values per measurement, one shard per request
  tcz/00..31.json       Zecha: protein group and label curves per replicate, likewise
  fn/00..31.json        protein names and function blurbs from UniProt, likewise
pipeline/
  schema.sql            SQLite schema
  load_li2021.py        supplementary tables  ->  SQLite
  validate_li2021.py    30 checks against values stated in the paper
  extract_zecha2018_curves.py   104 MB peptide table  ->  one row per curve
  load_zecha2018.py     adds Zecha 2018 to the SQLite database
  validate_zecha2018.py 20 checks against values stated in that paper
  export_web.py         SQLite  ->  the CSV files and curve shards
  stamp_version.py      puts a version in index.html; run before committing
  build_go.py           SQLite + GO files  ->  go.json
  build_function.py     measurements.csv + UniProt export  ->  fn/ shards
  source/
    NIHMS1747401-supplement-Table_S1.xlsx
    NIHMS1747401-supplement-Table_S2.xlsx
    SOURCE.md           provenance, checksums, sheet layout
```

The website is static — no backend, no build step. Everything happens in the
visitor's browser.

### Why the data is split

The table needs every measurement, so `measurements.csv` loads up front. The
decay curves and the descriptions only ever concern the one selected protein,
so shipping all of them cost 5.5 MB to draw four curves. Both are split into 32
shards by an FNV-1a hash of the protein's base accession, and the page fetches a
shard when a protein is selected, keeping the ones it has seen. Isoforms hash
with their canonical accession, so one protein never needs two shards.

That hash is written out three times — `export_web.py`, `build_function.py` and
`app.js`. Change one and you must change all three, or the page will ask for the
wrong file. Each copy says so.

With both studies, opening the page costs 3.3 MB uncompressed (about 1110 KB on the
wire), and selecting a protein costs about 239 KB uncompressed once per shard.

`halflife.db` is **not** tracked. It is derived, 31 MB, and rebuilt in full on
every run, which would bloat the repository's history for no gain.

## Rebuilding from source

Requires Python 3 with `pandas`, `numpy` and `openpyxl`.

```bash
pip install pandas numpy openpyxl
```

From the repository root:

```
# 1. Load the supplementary tables into SQLite
python pipeline/load_li2021.py pipeline/schema.sql pipeline/source/NIHMS1747401-supplement-Table_S1.xlsx pipeline/source/NIHMS1747401-supplement-Table_S2.xlsx halflife.db

# 1b. Add Zecha et al. 2018 (download its tables first; see pipeline/source/SOURCE.md)
python pipeline/extract_zecha2018_curves.py supp_RA118.000583_134915_1_supp_65959_p3f7xm.xlsx zecha_curves.csv
python pipeline/load_zecha2018.py halflife.db supp_RA118.000583_134915_1_supp_65961_p3f7xq.xlsx zecha_curves.csv

# 2. Check the results against the papers
python pipeline/validate_li2021.py halflife.db
python pipeline/validate_zecha2018.py halflife.db

# 3. Regenerate the files the website loads
python pipeline/export_web.py halflife.db data

# 4. Stamp the new version into index.html, so browsers do not mix old and new files
python pipeline/stamp_version.py
```

Each command is a single line, so it works in bash and PowerShell alike.

Step 1b is optional: without it the Li files still rebuild. Step 1 prints row
counts, step 2 prints `30/30` and `20/20 checks passed`, and step 3
reproduces `data/measurements.csv` and the `data/tc/` shards byte for byte.

Rebuilding the gene ontology data is a separate, optional step, because it needs
two large files that are not committed. Download them first (URLs, versions and
checksums are in `pipeline/source/SOURCE.md`), then:

```
python pipeline/build_go.py halflife.db go-basic.obo goa_human.gaf.gz data
```

The protein descriptions are optional in the same way. Fetch the UniProt export
described in `pipeline/source/SOURCE.md`, then:

```
python pipeline/build_function.py data/measurements.csv human_reviewed.tsv data
```

Note this one reads `data/measurements.csv` rather than the database, so it runs
after step 3. It covers 95.5% of accessions; the rest are unreviewed TrEMBL
entries with no curated description, and the page simply shows no blurb for
them. Because UniProt re-releases every eight weeks, rebuilding will not
reproduce the committed `data/fn/` shards byte for byte — unlike steps 1–3.

On Windows, git may then report `data/measurements.csv` as modified. That is
`core.autocrlf` rewriting line endings in the working copy, not a change in
content — `git diff` will show no differences.

To view the site locally, serve the folder over HTTP — opening `index.html`
directly will not work, because the browser blocks `fetch` on `file://` URLs:

```bash
python -m http.server 8000
```

Then open <http://localhost:8000>.

## How the data is curated

The design rules, in order of how much they matter:

**Studies are never averaged together.** Every value stays tied to its study,
its sample (cell line or tissue) and its method. Different methods measure
different things and often correlate poorly; merging them would destroy the
information needed to judge a number.

**Values are stored as published.** Nothing is re-fitted or adjusted. Accessions
are kept exactly as the paper reported them, with a canonical base accession
stored alongside so studies can be joined later.

**Column headers are checked, not assumed.** The loader stops with an error if a
sheet does not have the expected columns, rather than silently reading the wrong
one — the failure mode for this kind of project is plausible-looking wrong
numbers, not crashes.

**Nothing is silently fixed.** Anything unexpected is written to a `load_issue`
table. The current load records 446 issues: 423 cases of a canonical entry and
an isoform sharing a base accession, and 23 proteins with a blank gene symbol.

### Validation

`validate_li2021.py` checks the loaded data against facts stated in the paper's
own text, not against itself. It verifies row counts per sheet, the short-lived
counts per cell line (403, 415, 508, 464), the total of 1,790 short-lived events
after the authors' ECM exclusions, internal consistency of the short-lived
definition, and individual values quoted in the paper — Geminin at 3–4 h,
PRELID3B at ~0.3 h, ATRX at 2.1 h in U2OS, GMDS at 0.9 h in HCT116, and TP53's
stabilisation in HEK293T.

It also re-fits all 4,667 linear-model half-lives from the stored time courses
and compares them with the published values. Median relative error: 0.44%.

`validate_zecha2018.py` does the same for Zecha et al.: the 7,203 protein groups and
238,489 curve fits, the 37.8 h median, and the values quoted for CCNB1, RPL32, CHTF8,
FAU, FADS2 and RPL18. It also recombines the stored curves by the paper's rule (median
of log-transformed rates) and recovers every published rate. One thing does not match:
the paper's Figure 3B gives slightly more proteins with synthesis curves than Table S1
contains, which the script reports as a note.

## Citation

The measurements are the authors' work. **Cite the papers**, not this repository:

> Li J, Cai Z, Vaites LP, Shen N, Mitchell DC, Huttlin EL, Paulo JA, Harry BL,
> Gygi SP. Proteome-wide mapping of short-lived proteins in human cells.
> *Molecular Cell* 81(22):4722–4735.e5 (2021).
> https://doi.org/10.1016/j.molcel.2021.09.015

> Zecha J, Meng C, Zolg DP, Samaras P, Wilhelm M, Kuster B. Peptide Level Turnover
> Measurements Enable the Study of Proteoform Dynamics.
> *Molecular & Cellular Proteomics* 17(5):974–992 (2018).
> https://doi.org/10.1074/mcp.RA118.000583

Raw mass spectrometry data: ProteomeXchange
[PXD024513](https://proteomecentral.proteomexchange.org/dataset/PXD024513) (Li) and
[PXD008579](https://proteomecentral.proteomexchange.org/dataset/PXD008579) (Zecha).

If this site or its curation was useful, link to it alongside the citation
above.

## Licence

Two different things live in this repository, under two different terms.

**The code is MIT licensed** — `LICENSE` covers the schema, the loader, the
validation script, the exporter and the website itself. Reuse it freely.

**The data is not ours to license.** The measurements, and the supplementary
tables in `pipeline/source/`, are the work of Li et al. and belong to them and
their publisher. GitHub will label this repository "MIT" because that is what
the licence file says; that label applies to the code only.

**The gene ontology data in `data/go.json`** derives from the Gene Ontology and
UniProt-GOA, both released under CC BY 4.0 and cited in
`pipeline/source/SOURCE.md`.

**The protein descriptions in `data/fn/`** are abridged from
UniProtKB/Swiss-Prot, also CC BY 4.0, and cited there too.

### Reuse of the source tables

Zecha et al. 2018 is published under exclusive licence to ASBMB. Its tables are not
reproduced here; the values shown on the site are, with attribution.

The PMC record for Li et al.
([PMC8892350](https://pmc.ncbi.nlm.nih.gov/articles/PMC8892350/)) carries the NIH
Public Access author-manuscript banner and states no open-access licence. The
supplementary tables are reproduced here with attribution so the work can be
reproduced; see `pipeline/source/SOURCE.md`. Check the publisher's terms before
redistributing them further.

## Known limitations

- **Two studies, no shared cell line.** Differences between them mix method and cell type.
- **Accessions are from the UniProt releases the authors used** (February 2020 for Li,
  February 2016 for Zecha). Some may since have been merged or retired; they have not been
  remapped to a current release.
- **"Signal left at 8 h"** for entries with no fitted half-life is computed from
  Table S1 and lacks the authors' normalisation to long-lived proteins, so it is
  approximate.
- **The page has been tested in Chrome only**, at desktop width and in dark
  mode. The phone layout has been measured but not viewed.
- **No download button.** The page offers "Copy table" for the current
  selection; the full dataset is `data/measurements.csv`.
