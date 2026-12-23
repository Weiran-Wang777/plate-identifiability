# Data

This repository does **not** redistribute the input data. Everything needed comes from one public source.

## 1. Primary dataset (all manuscript numbers)

Hsu et al., *eLife* **32942** — "viscRNA-Seq" of dengue- and Zika-infected Huh7 cells.
DOI: `10.7554/eLife.32942` → supplementary file **7**.

Download and put these four files in the **repository root** (not in this folder):

| File | Shape | Notes |
|---|---|---|
| `DENV_counts.tsv` | 60,619 genes × 1,356 cells | first column `EnsemblID`; cells named `plate_well` |
| `DENV_metadata.tsv` | 1,356 rows | `cell`, `virus`, `MOI`, `time`, `viral_load` (raw viral reads) |
| `Zika_counts.tsv` | 60,619 × 904 | same layout |
| `Zika_metadata.tsv` | 904 rows | same layout |

After QC (`nFeature_RNA >= 200`) the objects hold **1,351** (DENV) and **901** (ZIKA) cells — the only cells dropped are those below 200 detected genes.

The count matrix contains **no** `MT-` genes and no mitochondrial percentage column; `viral_load` is the raw viral read count, whereas the manuscript's primary load variable is viral reads per million host transcripts, computed inside the scripts as `log1p(viral_load / nCount_RNA * 1e6)`.

## 2. External cross-check (optional, scripts 08–10 only)

The 10x CRISPR screen of the same cell line against DENV, WNV, YFV and LGTV — `emtab_huh7/sample_annotation.sdrf.txt` plus the count matrix. Used only to show that the sign of the HMGB1–load relation reproduces across four flaviviruses; it contributes no plate-level estimate and no number in the manuscript's tables.

## 3. VEEV direction check (Table S4)

A third public viscRNA-Seq dataset, VEEV (TC-83) in U-87 MG cells, GEO **GSE145815**. Download it
into `data/veev/` (see the README there). It supplies the direction check in Table S4 only; the
resulting table is shipped, so it is not needed to inspect the numbers.

## 4. What is version-controlled

`tables/` and `figures/` in this repository are the exact outputs behind the submitted tables and figures, produced from the dataset above with the scripts listed in the README. They are committed so that a reader can inspect the numbers without re-running the pipeline.

Objects (`*.rds`) and downloaded TSVs are ignored by git — rebuild them locally with `scripts/00_build_objects.R`.
