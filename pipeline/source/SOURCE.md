# Source data

These are the published supplementary tables that the pipeline reads. Those of Li
et al. 2021 are included unmodified, exactly as downloaded, so that part of the
database and website can be rebuilt from this repository alone. Those of Zecha et
al. 2018 are not included; see their section below.

## Li et al. 2021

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

## Zecha et al. 2018

Zecha J, Meng C, Zolg DP, Samaras P, Wilhelm M, Kuster B. Peptide Level Turnover
Measurements Enable the Study of Proteoform Dynamics. *Molecular & Cellular
Proteomics* 17(5):974–992 (2018).

- DOI: https://doi.org/10.1074/mcp.RA118.000583
- PubMed Central: https://pmc.ncbi.nlm.nih.gov/articles/PMC5930408
- Raw mass spectrometry data: ProteomeXchange PXD008579

**The tables are not committed.** The article states "Published under exclusive
license by The American Society for Biochemistry and Molecular Biology", and Table
S1 is 104 MB, just under GitHub's 100 MiB file limit. Download them from the
article's supplementary material:

| File | Table | Size | SHA-256 |
|---|---|---|---|
| `supp_RA118.000583_134915_1_supp_65959_p3f7xm.xlsx` | S1 | 104,460,755 bytes | `82500dc2afa38c0cfc56323fa4bac8cc36c73f2207981a558c1b97fd079988dd` |
| `supp_RA118.000583_134915_1_supp_65961_p3f7xq.xlsx` | S3 | 5,719,264 bytes | `aefa2610a58ef5550eb308c3692f15e0f4add6071fd10ec8fcf2a06bf2d444d1` |

Table S3, sheet "Properties and functions", has one row per protein group (7,203).
Used: the identifiers, `K`, `k`, `T50% [h]`, `T1/2 [h]`, unique peptides, and curve
and replicate counts. Its copied annotations (HPA, CORUM, GO and others) are not used.

Table S1, sheet "Evidence_fit parameter", has one row per peptide evidence (238,489).
The protein-group fit parameters are kept as published. The plotted curve points are
**derived here**: the median of a protein group's evidence ratios at each time, per
replicate and curve.

Table S2 (`..._65960_...`) compares MS1 and MS3 quantification and is not used.

## Gene Ontology annotations

`data/go.json` is built by `pipeline/build_go.py` from two files that are **not**
committed here, because together they are over 40 MB and both are reissued
regularly. Download them yourself to rebuild:

| File | URL | Version used | SHA-256 |
|---|---|---|---|
| `go-basic.obo` | https://current.geneontology.org/ontology/go-basic.obo | `releases/2026-07-26` | `b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc` |
| `goa_human.gaf.gz` | https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN/goa_human.gaf.gz | generated 2026-12-02, GO release 2026-11-30 | `f89605b89a8692e9d5afd20cd12323f646666636ab3e72b314e253fce552f5fe` |

Both the Gene Ontology and UniProt-GOA are released under CC BY 4.0, so unlike
the supplementary tables above they carry an explicit reuse licence. Cite:

> Ashburner M et al. Gene Ontology: tool for the unification of biology.
> *Nature Genetics* 25(1):25–29 (2000). https://doi.org/10.1038/75556
>
> The Gene Ontology Consortium. The Gene Ontology knowledgebase in 2023.
> *Genetics* 224(1):iyad031 (2023). https://doi.org/10.1093/genetics/iyad031

## Protein names and function descriptions

The `data/fn/` shards are built by `pipeline/build_function.py` from a UniProtKB
export that is **not** committed here: it is 14 MB, of which we keep about a
fifth, and UniProt re-releases it every eight weeks.

| Field | Value |
|---|---|
| Endpoint | `https://rest.uniprot.org/uniprotkb/search` |
| Query | `(organism_id:9606) AND (reviewed:true)` |
| Fields | `accession,protein_name,cc_function` |
| Format | `tsv`, paged at `size=500` |
| Release used | `2026_04` (04-November-2026) |
| Rows | 20,429 |
| SHA-256 of the export | `1793186ec8dc474753419e3da1cb45a66f6dca51e9749b7b631a5d07318e0fb4` |

These shards, and `go.json`, were built before Zecha et al. 2018 was added, so about
300 proteins found only in that study have no description, and gene ontology terms list
only proteins with a fitted half-life in Li et al. 2021. Rebuilding both picks up the rest.

Reviewed (Swiss-Prot) entries only, which is why coverage is 95.7% of the
accessions in the data rather than 100%: the rest are unreviewed TrEMBL
accessions with no curated description. 88.8% carry function text; the
remainder have a name only. Isoform accessions have no entry of their own and
resolve to their canonical accession.

The build strips UniProt's evidence tags (`{ECO:...}`), citations
(`(PubMed:...)`) and hedges (`(By similarity)`), then trims to whole sentences
within about 260 characters. **The stored text is therefore an abridgement, not
the UniProt record.** The page labels it "Description from UniProt" and links to
the full entry.

UniProtKB is released under CC BY 4.0. Cite:

> The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2025.
> *Nucleic Acids Research* 53(D1):D609–D617 (2025).
> https://doi.org/10.1093/nar/gkae1010

## Reuse

For Li et al. 2021, the PMC record carries the NIH Public Access author-manuscript banner and does
not state an open-access licence (no CC BY or similar) for the article or its
supplementary files. The files are reproduced here for reproducibility and are
attributed above; the underlying measurements are the authors' work and should
be cited as the paper, not as this repository.

If you intend to redistribute these files further, check the publisher's terms
first, or download them yourself from the PMC link above.
