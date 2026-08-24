# Analysis scripts

Scripts used to generate the processed data files and the manuscript figures for
the CITE-seq and FLASH-seq datasets in this submission.

- **Author:** Zhongyi Wang (<zhongyi.wang@novartis.com>)
- **Prepared for release:** 2026-07-28

## Environment

The manuscript figures were rendered with **R 4.2.3** and the project **renv**
library (Bioconductor 3.15). Two files document/recreate this environment:

- `environment.yml` — a conda specification (`conda env create -f environment.yml`)
  pinning R 4.2.3 and the top-level R/Bioconductor packages to the versions used.
- `R_sessionInfo.txt` — the full `sessionInfo()` from rendering `Figure_1.Rmd` and
  `Figure_7.Rmd`, including all transitive dependencies and their exact versions.

Some packages/versions may not resolve identically on conda channels; the
authoritative reference for exact versions is `R_sessionInfo.txt`.

## Placeholders

Author-internal filesystem paths were replaced with generic placeholders so the
scripts can be released publicly. Substitute your own locations when re-running:

| Placeholder | Meaning |
|---|---|
| `<PROJECT_DIR>` | Root of the original analysis project (CITE-seq or FLASH-seq) |
| `<RAW_DATA_DIR>` | Directory holding the raw sequencing (FASTQ) data |
| `<ANALYSIS_UTILS>` | Shared helper libraries — bundled here under `Scripts/lib/analysis_utils/` |
| `<PIPELINE_DIR>` | Upstream single-cell processing pipeline directory |
| `<SEQ_RUN>` | Internal sequencing-run/order identifier |
| `<USER_DIR>`, `<HOME>` | Other author-internal locations |

The intermediate objects referenced with `<PROJECT_DIR>/output/...` are produced by
the scripts themselves; only the released objects listed below are included in this
submission.

## Folder layout

```
Scripts/
├── CITEseq/
│   ├── config.yaml                     configuration for CITEseq_analysis.Rmd
│   ├── processing/CITEseq_analysis.Rmd  full CITE-seq processing pipeline
│   └── figures/Figure_1.Rmd
├── FLASHseq/
│   ├── processing/FLASHseq_analysis.Rmd  full FLASH-seq processing pipeline
│   └── figures/Figure_7.Rmd
└── lib/                                associated helper code (sourced by the scripts)
    ├── analysis_utils/rnaseq/{enhancedVolcano,gopathway,rnafunc}.R
    ├── analysis_utils/scrnaseq/functions.R
    ├── scData_integration.R
    ├── anno/                           reference annotation read by the scripts
    └── annotation/                     HGNC gene-group tables (mito / ribosomal)
```

When re-running, point the `source()` placeholders at the bundled copies:
`<ANALYSIS_UTILS>` → `Scripts/lib/analysis_utils`; `scData_integration.R` is in
`Scripts/lib/`.

## CITE-seq — processing

| Script | Produces |
|---|---|
| `CITEseq/processing/CITEseq_analysis.Rmd` | Full CITE-seq pipeline (ingest Cell Ranger `filtered_feature_bc_matrix` → QC/preprocess → integrate → cluster → annotate). **Released objects:** `CITEseq/processed/CITEseq_processed_final.{rds,h5ad}` (the `.h5ad` is produced from the `.rds` by the conversion chunk in the script, via a transient `.h5Seurat`). Reads inputs from `CITEseq/count_matrices/` and settings from `CITEseq/config.yaml`. |

## CITE-seq — figures

| Script | Produces | Reads |
|---|---|---|
| `CITEseq/figures/Figure_1.Rmd` | Manuscript Figure 1 | `CITEseq/processed/CITEseq_processed_final.rds` |

## FLASH-seq — processing

| Script | Produces |
|---|---|
| `FLASHseq/processing/FLASHseq_analysis.Rmd` | Full FLASH-seq pipeline (PISCES pseudobulk + QC + DESeq2). **Released objects:** `FLASHseq/processed/deseq2_dataset.rds`, `deseq2_results_between_cell_groups.rds`, `DESeq2_DE_results_between_sample_types_for_each_cell_group.rds`. Reads inputs from `FLASHseq/count_matrices/`. |

## FLASH-seq — figures

| Script | Produces | Reads |
|---|---|---|
| `FLASHseq/figures/Figure_7.Rmd` | Manuscript Figure 7 | Released FLASH-seq objects in `FLASHseq/processed/` |

## Associated code (`lib/`)

Shared helper functions `source()`-d by the analysis and figure scripts:

| File | Purpose |
|---|---|
| `lib/analysis_utils/rnaseq/rnafunc.R` | Bulk RNA-seq / DESeq2 utilities |
| `lib/analysis_utils/rnaseq/gopathway.R` | GO / pathway enrichment |
| `lib/analysis_utils/rnaseq/enhancedVolcano.R` | EnhancedVolcano plotting wrappers |
| `lib/analysis_utils/scrnaseq/functions.R` | Single-cell analysis utilities |
| `lib/scData_integration.R` | Single-cell data integration helpers |

### Reference annotation (`lib/anno/`, `lib/annotation/`)

Static reference tables read by the scripts: `gene_protein_names.txt`,
`hg38.riboGenes.rds`, `Homo_sapiens.GRCh38.Ensembl95.all_genes.txt`,
and the two HGNC gene-group CSVs
(`human_mitochondrial genome_HGNC_group1972.csv`, `human_ribosomal_proteins_HGNC_group1054.csv`).

### External data not bundled

The CITE-seq script also reads experimental inputs that are **not** part of this
code release: per-donor VDJ contig annotations (`data/vdj/donor*/filtered_contig_annotations.csv`).
All `output/rda/*.rds` and `output/deseq2/*.rds` paths are produced by running the
scripts themselves; the released objects are provided under `CITEseq/processed/`
and `FLASHseq/processed/`.

## License

The code in this repository is released under the MIT License — see
[`LICENSE`](LICENSE).

The reference annotation tables under `lib/anno/` and `lib/annotation/` are
redistributed from their original sources (Ensembl, HGNC) and remain subject to
those sources' own terms.
