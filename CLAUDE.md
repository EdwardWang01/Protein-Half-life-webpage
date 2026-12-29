# CLAUDE.md

A static site showing proteome-wide protein half-lives from two studies: Li et al. 2021
(cycloheximide chase, four human cell lines) and Zecha et al. 2018 (pulsed SILAC, HeLa). No backend, no build step. Published with GitHub Pages at
https://edwardwang01.github.io/Protein-Half-life-webpage/

`README.md` explains the data and the pipeline. `docs/PROJECT-NOTES.md` carries the
current state, open issues and what to do next. This file is only the things that are
easy to break.

## Layout

```
index.html  style.css  app.js        the whole site
data/   measurements.csv (Li), zecha2018.csv, go.json    loaded on open
        tc/ (Li), tcz/ (Zecha), fn/                      32 shards each, per protein
pipeline/                            SQLite schema, loaders, validation, exporters
pipeline/source/                     the paper's XLSX tables + SOURCE.md provenance
```

## Invariants

**The shard hash is written three times** — `pipeline/export_web.py`,
`pipeline/build_function.py` and `app.js`. It is FNV-1a over the protein's *base*
accession, mod 32. Change one copy and the page silently fetches the wrong file. There is
no way to share it between Python and JavaScript on a static site.

**Never average across studies, methods or cell lines.** Every value stays tied to its
study and sample. This is the point of the schema, not a detail. On the page that means the
table's opening order (shortest Li half-life), the combined curve, ranks and gene ontology medians stay within one study.

**"Short-lived" is Li 2021's category.** Zecha defines none, so `is_short_lived` is NULL there.
Do not apply the 8 h cutoff to it.

**Zecha's `T1/2` and `T50%` are different quantities.** `T1/2` has cell division subtracted and is
the half-life shown; `T50%` (`label_half_time_hours`) does not. 'inf.' is published data with its
own status, `half_life_infinite`, not a missing value.

**`quantified_no_half_life` is a real result**, distinct from missing data and from "long
lived". Do not filter it away silently or fold it into nulls. TP53 in HEK293T is the
worked example.

**The Li steps of the pipeline are byte-reproducible** — `measurements.csv` and `data/tc/`
must rebuild identically; check with `git hash-object`. `data/fn/` is *not*: it comes from
UniProt, which re-releases every eight weeks.

**Run `python -I pipeline/stamp_version.py` before committing** any change to `app.js`, `style.css` or
`data/`. It stamps `?v=` into `index.html`, which `app.js` passes on to every data file. Without it,
returning visitors get new code with old cached data and the page breaks. `--check` verifies it.

**All text from data reaches the DOM through `textContent`**, never `innerHTML`.

**Colour means one thing each**: the five cell lines have fixed hues, red (`--hit`) marks
what the viewer searched or selected, violet (`--go`) marks gene ontology members.

**`halflife.db` is not tracked** (31 MB, fully derived). `.gitignore` covers `*.db`.

## Working in this repo

`git` is not on PATH. Use GitHub Desktop's bundled binary — the path contains the app
version, so re-check it after an update:

```powershell
C:\Users\edwan\AppData\Local\GitHubDesktop\app-3.5.2\resources\app\git\cmd\git.exe
```

**Claude commits; the user pushes from GitHub Desktop.** There are no GitHub credentials
reachable from the shell, so `git push` fails with `could not read Username`. Do not try
to work around it.

Commit messages: write them to a file and use `git commit -F`. PowerShell mangles
here-strings containing double quotes when passing them to native commands.

`core.autocrlf=true`, so git may report `data/measurements.csv` as modified after a
rebuild. That is line endings in the working copy, not content; `git hash-object` will
match the committed blob.

## Viewing it

`fetch` is blocked on `file://`, so serve the folder:

```powershell
python -m http.server 8731 --bind 127.0.0.1
```

Every file is served with `max-age=600`, so after a deploy a browser may show the previous release
for up to ten minutes. The version stamp keeps it from mixing files of two releases.

## Rebuilding

```powershell
python -I pipeline/load_li2021.py pipeline/schema.sql pipeline/source/NIHMS1747401-supplement-Table_S1.xlsx pipeline/source/NIHMS1747401-supplement-Table_S2.xlsx halflife.db
python -I pipeline/extract_zecha2018_curves.py supp_RA118.000583_134915_1_supp_65959_p3f7xm.xlsx zecha_curves.csv
python -I pipeline/load_zecha2018.py halflife.db supp_RA118.000583_134915_1_supp_65961_p3f7xq.xlsx zecha_curves.csv
python -I pipeline/validate_li2021.py halflife.db
python -I pipeline/validate_zecha2018.py halflife.db
python -I pipeline/export_web.py halflife.db data
python -I pipeline/stamp_version.py
```

The validators must print `30/30` and `20/20 checks passed`. The Li loader deletes the database, so
Zecha always loads after it. The two Zecha tables are not in the repository (see `SOURCE.md`);
without them, skip those lines and the Li files still rebuild. The extract takes a minute or two
and only needs running once. The gene ontology and UniProt steps are optional
and need downloads described in `pipeline/source/SOURCE.md`.
