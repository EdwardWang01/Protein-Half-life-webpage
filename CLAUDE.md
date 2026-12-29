# CLAUDE.md

A static site showing proteome-wide protein half-lives (Li et al. 2021, cycloheximide
chase, four human cell lines). No backend, no build step. Published with GitHub Pages at
https://edwardwang01.github.io/Protein-Half-life-webpage/

`README.md` explains the data and the pipeline. `docs/PROJECT-NOTES.md` carries the
current state, open issues and what to do next. This file is only the things that are
easy to break.

## Layout

```
index.html  style.css  app.js        the whole site
data/   measurements.csv, go.json    loaded on open
        tc/NN.json, fn/NN.json       32 shards each, fetched per protein
pipeline/                            SQLite schema, loaders, validation, exporters
pipeline/source/                     the paper's XLSX tables + SOURCE.md provenance
```

## Invariants

**The shard hash is written three times** — `pipeline/export_web.py`,
`pipeline/build_function.py` and `app.js`. It is FNV-1a over the protein's *base*
accession, mod 32. Change one copy and the page silently fetches the wrong file. There is
no way to share it between Python and JavaScript on a static site.

**Never average across studies, methods or cell lines.** Every value stays tied to its
study and sample. This is the point of the schema, not a detail.

**`quantified_no_half_life` is a real result**, distinct from missing data and from "long
lived". Do not filter it away silently or fold it into nulls. TP53 in HEK293T is the
worked example.

**Steps 1–3 of the pipeline are byte-reproducible** — `measurements.csv` and `data/tc/`
must rebuild identically; check with `git hash-object`. `data/fn/` is *not*: it comes from
UniProt, which re-releases every eight weeks.

**All text from data reaches the DOM through `textContent`**, never `innerHTML`.

**Colour means one thing each**: the four cell lines have fixed hues, red (`--hit`) marks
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

After a deploy, hard-reload. Every file is served with `max-age=600`, so for ten minutes
a browser can mix newly fetched files with cached ones and the page breaks in confusing
ways.

## Rebuilding

```powershell
python -I pipeline/load_li2021.py pipeline/schema.sql pipeline/source/NIHMS1747401-supplement-Table_S1.xlsx pipeline/source/NIHMS1747401-supplement-Table_S2.xlsx halflife.db
python -I pipeline/validate_li2021.py halflife.db
python -I pipeline/export_web.py halflife.db data
```

Step 2 must print `30/30 checks passed`. The gene ontology and UniProt steps are optional
and need downloads described in `pipeline/source/SOURCE.md`.
