# Source data

These are the published supplementary tables that the pipeline reads. They are
included unmodified, exactly as downloaded, so that the database and the website
can be rebuilt from this repository alone.

## Paper

Li J, Cai Z, Vaites LP, Shen N, Mitchell DC, Huttlin EL, Paulo JA, Harry BL,
Gygi SP. Proteome-wide mapping of short-lived proteins in human cells.
*Molecular Cell* 81(22):4722–4735.e5 (2021).

- DOI: https://doi.org/10.1016/j.molcel.2021.09.015
- PubMed Central (author manuscript): https://pmc.ncbi.nlm.nih.gov/articles/PMC8892350/
- Raw mass spectrometry data: ProteomeXchange PXD024513

## Files

Downloaded from the Supplementary Materials section of the PMC record above.

| File | Size | SHA-256 |
|---|---|---|
| `NIHMS1747401-supplement-Table_S1.xlsx` | 4,145,141 bytes | `d8aa4e40b2d20721c86962459cb215b23e6c01f1f65dc222bc63ad7893d09c6b` |
| `NIHMS1747401-supplement-Table_S2.xlsx` | 757,070 bytes | `fb5777adfadc02ac25e2ec8fae61b9b5f6ac3c6729867e2000fdace8725a7960` |

Table S1 — "All protein quantifications in the four cell lines". One sheet per
cell line, plus a notes sheet. Columns: `Protein Id`, `Gene Symbol`,
`Number of peptides`, then 16 TMTpro channels (`CHX_0` ×4, `CHX_1` ×2,
`CHX_2` ×2, `CHX_4` ×2, `CHX_6` ×2, `CHX_8` ×4).

Table S2 — "Protein half-lives in the four cell lines". One sheet per cell line,
listing only proteins with a fitted half-life. Columns: `Uniprot ID`,
`Gene symbol`, the same 16 channels scaled to 1.0 at 0 h, then `Model`,
`Half-life`, `R2`, `Short-lived`.

Table S3 of the paper is not used and is not included here.

## Reuse

The PMC record carries the NIH Public Access author-manuscript banner and does
not state an open-access licence (no CC BY or similar) for the article or its
supplementary files. The files are reproduced here for reproducibility and are
attributed above; the underlying measurements are the authors' work and should
be cited as the paper, not as this repository.

If you intend to redistribute these files further, check the publisher's terms
first, or download them yourself from the PMC link above.
