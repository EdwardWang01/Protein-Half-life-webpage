# Project notes

State of the work, why it is the way it is, and what to do next.
Last updated 28 December 2026, when Zecha et al. 2018 was added.

`README.md` is for someone using the site or rebuilding the data. This file is for
someone picking the project back up. `CLAUDE.md` holds only the invariants.

## Where it stands

The site is live. Zecha et al. 2018 was added after the last push noted here, so check that
`main` has been pushed before assuming the live site shows it.

| | |
|---|---|
| Live | https://edwardwang01.github.io/Protein-Half-life-webpage/ |
| Data | Li et al. 2021, *Molecular Cell* 81(22):4722–4735 |
| Scope | 11,747 protein entries · 36,021 measurements · 6,418 fitted half-lives · 1,017 short-lived · 4 cell lines |
| Second study | Zecha et al. 2018, *Mol Cell Proteomics* 17(5):974–992 · HeLa · 7,203 protein groups |
| Validation | `validate_li2021.py` 30/30, `validate_zecha2018.py` 20/20, against values stated in the papers |
| Page weight | about 1110 KB compressed on open, ~64 KB per protein in an unseen shard |

## What the site does

**Table.** All 12,261 detected entries, 25 rows a page, sortable. One row per protein with a
column per cell line. Search by gene symbol or
accession. Filters: gene ontology term, hide isoforms. "Copy table" puts the current view
on the clipboard; links beside it download `measurements.csv` and `zecha2018.csv` in full.
**Their column names are explained in `index.html`, so update that text if an exporter changes them.**

**Ranked curve.** Every protein with a fitted half-life as one point, ordered shortest to
longest, 8 h cutoff marked, log or linear axis. Drawn as a curve per cell line, a combined
curve (median per protein), or one chosen cell line. It always shows the whole population,
even when the table is filtered — that is the point of it.

**Highlighting.** A search marks matches in red with labels and a percentile. A gene
ontology term marks its members in violet, on the curve and as a rug along the axis, and
reports the set's median against the median of everything plotted. Unmatched search terms
are named rather than silently dropped.

**Interaction.** Hovering a marked point names the protein, its accession, its cell line
and its rank. Clicking one puts that protein in the search box, which filters the table
and loads its decay curves below.

**Detail panel.** Per-cell-line decay curves over the 8 h chase, the fit behind each
half-life (model, R², peptide count), what each status means in words, sibling isoform
entries, and a UniProt description of what the protein does.

**Provenance.** Source tables, checksums, GO and UniProt versions, licences and reuse
position are all recorded in `pipeline/source/SOURCE.md`.

## Architecture

**Loading.** `measurements.csv` (545 KB on the wire) and `go.json` (447 KB) load on open,
because the table and the ontology menu need all of both. Time courses and descriptions
are split into 32 shards each, keyed by FNV-1a of the protein's base accession, and
fetched when a protein is selected. Shards already seen are kept. Isoforms hash with their
canonical accession, so one protein never needs two shards.

This replaced two monolithic files that cost 7.7 MB decoded to draw four curves for one
protein. See "Shard the per-protein data" below.

**State.** Plain module-scope variables in one IIFE in `app.js`; no framework. `f` holds
the filters, `selected` the current protein, `tokens` the parsed search. `ROWS` is built
once from the CSV and indexed by accession and by base accession.

**Rendering.** Hand-built SVG via `createElementNS`. The ranked curve thins each series to
one point per horizontal pixel, places labels greedily with x-aware de-overlap, and
hit-tests marked points by squared distance within 15 px.

**Async safety.** `renderDetail` takes a token; a shard that arrives after the viewer has
moved on is dropped, so one protein's curves can never appear under another's name.

## Decisions worth knowing

**Zecha et al. 2018 came before Mathieson.** It is one human sample rather than five, so it
tested the two-study page with the fewest other changes.

**Zecha is exported to its own files** (`zecha2018.csv`, `tcz/`), which keeps Li's rebuild byte
for byte and lets each study keep its own columns.

**A Zecha protein group shares a row with Li** when it has the same accession, or when it holds
exactly one of the accessions Li reported for that protein (693 cases). Where several fit, it keeps
its own row and the panel links the entries. The rule is `row_acc` in `export_web.py`; the
database keeps the published group whole.

**The protein panel shows one study at a time**, chosen with a switch whose buttons carry each
study's values, so the panel does not grow as studies are added. The choice carries over between
proteins, and clicking a point on a study's ranked curve opens that study. Studies are listed in
`STUDIES` in `app.js`; only the one on screen has its curves fetched.

**The table has no summary columns.** "Shortest" and "Short-lived" were removed: they repeated the
row, covered Li only, and took space later studies need. The table still opens sorted by shortest Li
half-life, named in a line above it, and "Copy table" keeps the short-lived count.

**The ranked curve shows one study at a time.** Its linear axis stops at the 99th percentile for
Zecha, because a few half-lives run to thousands of hours.

**Studies are never averaged.** The schema ties every value to a study, sample and method.
A second study is meant to sit alongside the first, not be merged into it.

**`quantified_no_half_life` is modelled explicitly.** A protein detected with no fitted
half-life is not missing data and not evidence of stability. The UI says so in words
wherever it appears.

**The "Show" status filter was removed** (was: short-lived / fitted / none fitted /
everything). It defaulted to short-lived, so the page opened on 1,017 of 6,418 fitted
values, and once clicking a curve point filled the search box, clicking any point above
8 h produced an empty table. The table now shows everything and status is read per cell
line from the row.

**Cell-line buttons and the half-life range were removed** as clutter; the ranked curve's
own menu covers cell lines, and sorting covers ranges. `f.lines` survives internally as a
constant all-four so the column and summary code did not have to change.

**The "Current selection" summary and histogram were removed.** The ranked curve shows the
same distribution better, and the pager already carries the row count.

**Descriptions are built into the pipeline, not fetched at runtime.** A live UniProt call
would have been thirty lines, but it would have given the page a third-party runtime
dependency it has never had, broken offline use, and sent every visitor's lookups to
UniProt. Building them keeps the promise that the site rebuilds from this repository.

**The paper's supplementary tables are committed** even though PMC states no open-access
licence, on the reasoning that `measurements.csv` already redistributes the same values,
so this changes degree not kind. The position is documented rather than hidden, in
`SOURCE.md` and the README.

**The search box is the only place "which protein" lives.** Clicking a point writes there
rather than setting a second kind of selection that could disagree with it.

**Gene ontology size limits apply per study.** A term is offered if 20 to 600 of its members are
plotted in at least one study. Counting the studies together would have dropped terms that suit
Li's curves. Counts in the menu cover both studies, so a term can mark fewer points than it lists.

## Open issues

**`halflife.db` has no published home.** It is 31 MB, derived, and untracked. Anyone
wanting it must rebuild. A GitHub Release attachment is the obvious fix; Zenodo would also
give the project a DOI.

**The copyright line is unverified.** `LICENSE` says `Copyright (c) 2026 Edward Wang`,
inferred from the git config. Confirm the name, and check whether the institution has a
claim on work of this kind before relying on the MIT grant.

**The repository lives in OneDrive.** Sync and git do not always agree. Moving it to a
plain local path is advisable.

**Deploys can serve a mixed set for ten minutes.** Everything carries `max-age=600` with
no cache-busting in asset URLs, so a visitor can get a new `index.html` with an old
`app.js`. This has already caused one false bug report. Hashed filenames or a version
query string would end it.

**The hover readout is mouse-only.** Not reachable by keyboard or touch. The filtered
table is the accessible route to the same numbers, but the chart itself is not.

**Dense clicking at the long-lived end.** The right-hand end of the ranked curve can have
three marked points within 15 px, because the longest-lived protein in each cell line
lands in nearly the same place. A click there is close to a coin toss between neighbours;
the tooltip at least shows which one is under the cursor first.

**`go.json` loads in full on open** (447 KB) although only term names and sizes are needed
until a term is chosen. Splitting it into an index plus per-term members would cut the
opening weight further.

**The phone layout has never been looked at.** The CSS has breakpoints at 1080 px and
640 px, and the detail panel goes static below 1080, but nobody has opened it on a phone.

**There is no CSV download.** "Copy table" is the stand-in.

## Next steps

### Add Mathieson et al. 2018 as the third study

*Nature Communications* 9:689, https://doi.org/10.1038/s41467-018-03106-1, CC BY 4.0. Pulsed SILAC
in five non-dividing cell types: B cells, NK cells, monocytes, hepatocytes and mouse neurons. It
needs Supplementary Data 2 (the half-lives) from the article page. Three things differ from Zecha:
there is no cell-division correction, because the cells do not divide; one sample is mouse, so it
cannot join human rows by accession; and with ten samples the table needs a way to choose columns.

What it needs:

1. A loader per study. `load_li2021.py` is specific to those tables; the schema is not.
   Write `load_mathieson2018.py` beside it rather than generalising the first one.
2. A validation script per study, checking against values stated in that paper.
3. Page support. `app.js` now handles two studies, but by name (`N_LI`, `HELA`,
   `parseZecha`, `renderZecha`). The protein panel already works from a list (`STUDIES`); a third
   study is the point to move the table and ranked curve onto it too.
4. A decision about comparison. Showing two methods side by side for one protein is
   useful; a combined number would be wrong. The UI must make the method visible at the
   point of comparison, not in a footnote.

Other candidates: the Ross/Schwanhäusser lineage for mRNA-and-protein turnover.

### Smaller, independent

- **Shareable URLs.** Put the search term, gene ontology term, curve mode and selected
  protein in the query string so a link can open on a specific view. Offered twice during
  this session and never taken up; it is the cheapest remaining win.
- **Publish the database** as a Release asset, and archive with Zenodo for a DOI.
- **Cache-busting** on asset URLs, to close the ten-minute mixed-deploy window.
- **A CSV download** of the current view.
- **Split `go.json`** into an index plus per-term member lists.
- **Look at the site on a phone** before assuming the breakpoints work.
