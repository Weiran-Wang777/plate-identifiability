# Plate-level identifiability of dose–response slopes in plate-based single-cell RNA-seq

Companion code and analysis outputs for the manuscript *"One plate per condition: a protocol for deciding whether plate-level inference is identifiable in plate-based single-cell transcriptomics"* (submitted as a **Problem solving protocol** to *Briefings in Bioinformatics*).

The repository implements a three-step diagnostic for plate-based designs:

1. **ICC** — the share of slope variance that is between plates, estimated from per-plate slopes;
2. **k80** — the minimum number of plates at which the lower bound of the τ² interval exceeds zero in 80% of simulated runs;
3. **MDE** — the minimum detectable slope at that number of plates (power 0.80, *t* interval with k − 1 df).

Both quantities come from the same simulation grid, so a study can be checked against its own design before any conclusion is drawn.

---

## Key results reproduced by this code

| Quantity | DENV (≥5, 8 plates) | ZIKA (≥5, 3 plates) |
|---|---|---|
| Cell-level slope, plate ignored | −0.0656 (SE 0.008, p = 6e−18) | — |
| Cell-level slope, plate-clustered (CR0) | −0.0656 (SE 0.0390, p = 0.093) | — |
| Mixed model (random intercept) | −0.0717 (SE 0.0124, p = 8e−09) | −0.1105 (SE 0.0113, p = 1e−22) |
| Plate-level meta-analysis (DL) | −0.0576 [−0.1001, −0.0152], p = 0.008 | −0.0759 [−0.1643, +0.0125], p = 0.092 |
| ICC | 0.6537 | 0.8660 |
| k80 at the observed ICC | 14 plates | 5 plates |
| Realised identifiability at k | 59% | 60% |
| Realised slope / MDE | 80% | 23% |

Threshold table (Table 2): ICC 0.50 → **32** plates; ICC 0.65 → **14**; ICC 0.87 → **5**. MDE at those settings: 0.0716 (DENV, k = 8, ICC 0.65), 0.2117 (ZIKA, k = 4), 0.3239 (ZIKA, k = 3).

---

## Data

All input data are public and are **not** redistributed here.

The code and the derived tables in `tables/` and `figures/` are released under the MIT licence (see `LICENSE`). The original eLife 32942 and GSE145815 data remain under their own licences (CC BY 4.0 for eLife 32942) and are not relicensed here.

- Source: Hsu et al., *eLife* **32942** (viscRNA-Seq of DENV- and ZIKA-infected Huh7 cells), DOI `10.7554/eLife.32942`, supplementary file 7.
- Download and place these four files in the repository root:
  - `DENV_counts.tsv` (Ensembl ID × cell, 60,619 × 1,356)
  - `DENV_metadata.tsv` (`cell`, `virus`, `MOI`, `time`, `viral_load`)
  - `Zika_counts.tsv` (60,619 × 904)
  - `Zika_metadata.tsv`
- The external 10x CRISPR screen used only as a cross-check (scripts 08–10) is from the `emtab_huh7` supplement and is not required for any number in the manuscript.

### External check dataset (Table S4)

The direction check in Table S4 uses a second public viscRNA-Seq dataset, VEEV (TC-83) infection of U-87 MG cells, GEO **GSE145815** (Yao et al., *PLoS Negl Trop Dis* 2021, 15(3): e0009306). Download its count matrix and per-cell metadata into `data/veev/`; `scripts/47_veev_strict.py` writes `tables/x_veev_strict.tsv`, which is shipped here. QC follows the original study on the metadata `coverage` column (`coverage > 3e5` and more than 500 detected genes), giving 1 930 cells on 6 plates. The ERCC criterion of the original paper cannot be applied, since the public count table contains host genes only; this is one of the two reasons the cell count differs from the 2 004 reported there.

Both VEEV scripts also accept the directory through the `VEEV_DIR` environment variable, so the files do not have to be copied into `data/veev/`. This path was exercised on 2026-12-11 against the GSE145815 tables: 2 301 cells, 1 930 passing strict QC, and both shipped tables (`x_veev_strict.tsv`, `x_veev_probe.tsv`) came back byte for byte identical.

Culture format: FACS (Sony SH800) → 384-well plates → modified Smart-seq2 → NextSeq 500. DENV: 12 plates (4 time points × 3 MOI); ZIKA: 8 plates (4 time points × 2 MOI, MOI 10 not sorted because of cell death). One plate per "time × MOI" condition.

---

## Requirements

- R ≥ 4.4 (tested on 4.4.1, Windows 11)
- CRAN/Bioconductor: `Seurat` (5.x), `SeuratObject`, `lme4`, `sandwich`, `data.table`, `org.Hs.eg.db`, `AnnotationDbi`, `ggplot2`, `ggrepel`, `cowplot`, `ragg`
- Python ≥ 3.9 with `python-docx` (only for rebuilding the manuscripts from `scripts/build_paper_*.py`), plus `numpy`/`pandas`/`scipy` for the VEEV check (`scripts/47_veev_strict.py`)
- Optional: R ≥ 4.4 with `devEMF` for vector figures

No script contains a machine-specific path. If your R packages live outside the default library, export `R_LIBS_PLATE` before running and every script will prepend it:

```bash
export R_LIBS_PLATE=/path/to/your/R/library   # Windows: set R_LIBS_PLATE=D:/Rpackages
```

Every path inside the pipeline is derived from `root`, which `set_root.R` writes or which defaults to the working directory. Legacy scripts `01`–`04` read objects from an earlier exploratory tree that is not part of this repository; point `PLATE_ID_LEGACY` at it if you still have it, otherwise skip those scripts — nothing in `tables/` or `figures/` depends on them. Manuscript builders write into `manuscript/`.

---

## Quick start

```bash
git clone <this repo> plate-identifiability
cd plate-identifiability
# put the four eLife TSV files here (see Data)

Rscript set_root.R "$(pwd)"          # rewrites the `root <- ...` line in every script
Rscript scripts/00_build_objects.R   # 4 TSV -> denv_clean.rds / zika_clean.rds
Rscript scripts/35_rpm_models.R      # main calibrations, meta-analysis, variance, random slopes
Rscript scripts/36_rpm_power_sim.R   # 3 000-replicate grid, superseded (kept for the audit trail)
Rscript scripts/36b_power_ns20k.R    # 20 000-replicate grid -> tables/v9_power_icc_rpm_nsim20000.tsv (Table 2, Figure 2A)
Rscript scripts/37_fig_rpm.R         # Figures 1-2
Rscript scripts/39_gene_level.R      # whole-transcriptome pass, Figure 3
Rscript scripts/40_vw_sensitivity.R  # k80 robustness to within-plate variance
Rscript scripts/43_gene_level_grading.R  # four-tier grading
Rscript scripts/44_fig_grading.R     # Figure 4
Rscript scripts/45_plate_overlap_clean.R # load / plate / time collinearity
Rscript scripts/47_core_recheck.R    # independent recomputation of Tables 1-5 from the RDS objects
Rscript scripts/48_gene_survival_icc.R # survival by standard-error ratio and |b| (Section 5)
python  scripts/47_veev_strict.py    # VEEV QC and plate-level slopes, Table S4
python  scripts/build_paper_cn.py --bib --veev   # Chinese manuscript -> manuscript/
python  scripts/build_paper_en.py                # long English version
python  scripts/build_paper_en_short.py          # 5 000-word version + supplementary tables
```

`scripts/00_build_objects.R` replaces the internal exploratory chain (01–04) and needs only the published supplement: it maps Ensembl IDs to symbols for the cell-cycle scoring and keeps every unannotated row, so `nCount_RNA` — and therefore the per-million denominator — is identical to the manuscript objects.

---

## Verified reproduction

Objects rebuilt from the public TSVs, then re-running scripts `35` give **the same table to four significant digits** for all four rows of Table 1:

```
virus  thr  k  n    beta     se     p        tau2     icc
DENV   >=5  8  922  -0.0576  0.0217 0.00783  0.00253  0.6537
DENV   >=1  9  985  -0.0373  0.0182 0.0404   0.00174  0.5107
ZIKA   >=5  3  222  -0.0759  0.0451 0.0924   0.00533  0.8660
ZIKA   >=1  4  285  -0.0447  0.0302 0.138    0.00306  0.8208
```

Cells after QC: 1,351 (DENV) and 901 (ZIKA); every discarded cell has `nFeature_RNA < 200`.

A second, end-to-end pass was run before submission: scripts `35`, `36b`, `37`, `38`, `39`, `40`, `43`, `44`, `45`, `47_core_recheck.R` and `47_veev_strict.py` were executed from the shipped RDS objects in a clean working directory and every output was compared with the shipped file by MD5. All 18 TSVs and the RDS file in `tables/`, and all four PNGs in `figures/`, came back identical, and the console output of `47_core_recheck.R` repeated the reported estimates (−0.0656, −0.0717, −0.0576, τ² = 0.00253, ICC = 0.6537, prediction interval −0.1915 to 0.0763). The pass caught one stale artifact: `v4_per_plate_appendix_rpm.tsv` and Table S1 carried plate identifiers with a leading `X` inherited from the cell-name prefix, while scripts `35` writes the bare barcode. The shipped table and Table S1 now carry the barcode, and Table S1 is generated from the table itself rather than typed in.

A third pass started from the public supplement instead of the shipped objects: the four eLife TSVs were downloaded into a fresh copy of this repository, and `set_root.R`, `00_build_objects.R`, then every script of `run_all.R` plus `47_veev_strict.py` and `46_veev_probe.py` were run there. The two rebuilt objects matched the objects behind the manuscript in content — same cells in the same order, same genes, identical `counts` and `data` layers, zero difference in `nCount_RNA`, `nFeature_RNA`, `viral_load` and both cycle scores (the `.rds` files are not byte-identical because they are serialised at different times). All 18 TSVs, the RDS file and all four PNGs were then reproduced byte for byte, `47_core_recheck.R` printed the reported estimates again (naive −0.0656, lmer −0.0717, meta −0.0576, τ² = 0.00253, ICC = 0.6537, prediction interval −0.1915 to 0.0763), and `48_gene_survival_icc.R` printed the quintile survival rates 12.0/15.4/15.6/20.1/36.0% with the logistic odds ratios 1.35 (p = 6.2 × 10⁻¹⁶) and 1.53 (p = 6.7 × 10⁻²⁹).

That pass caught five defects which would have broken any fresh checkout. `00_build_objects.R` wrote its objects to `<root>/reanalysis_v3/objects_rebuilt` while every consumer reads `<root>/objects_rebuilt`. `39_gene_level.R`, `40_vw_sensitivity.R`, `45_plate_overlap_clean.R` and `47_core_recheck.R` still carried machine-local paths — `<root>/denv_clean.rds`, `<root>/reanalysis_v3/tables`, an absolute `D:/…` base and an absolute `root` respectively — so they only ran on the analysis machine; `45` in particular read a legacy object, not the rebuilt one. All five now derive every path from `root`. The same pass caught the second leftover of the `X` prefix: `v8_plate_overlap_denv.tsv` had been written from that legacy object, whose `orig.ident` reads `X1001700601`; the shipped table now carries the bare plate barcode used everywhere else.

A fourth pass (2026-12-11) started from **this zip**, not from the working copy: the archive was unpacked into an empty directory, the four eLife TSVs were added, `set_root.R` was run, and **`Rscript run_all.R --build` was executed as the only entry point**. Sixteen of the nineteen tables (`v4_*`, `v5_*`, `v7_*`, `v8_*`, `v9_*`) and all four PNGs were regenerated in under three minutes and were byte-identical to the shipped files; the remaining three (`v6_p1_within_plate_genes.tsv`, `x_veev_probe.tsv`, `x_veev_strict.tsv`) are carried unchanged from the archive because script `42` is not part of `run_all.R` and the VEEV series is not redistributed. `47_core_recheck.R` reproduced all four rows of Table 1 from the rebuilt objects — −0.0576, −0.0373, −0.0759, −0.0447 with τ² 0.00253, 0.00174, 0.00533, 0.00306 and ICC 0.6537, 0.5107, 0.8660, 0.8208 — and `48_gene_survival_icc.R` again printed 12.2/15.4/15.6/20.1/36.0% and the odds ratios 1.35 and 1.53.

That pass caught three defects, all now fixed. `run_all.R` had an unclosed parenthesis in its progress line, so `Rscript run_all.R` failed at parse time and the documented one-command entry point could not be used at all. The ZIKA block of `47_core_recheck.R` printed the fixed-effect pooled slope under the label `meta` (−0.1073 and −0.0669) while reporting the random-effects τ², so a reader comparing it with Table 1 (−0.0759 and −0.0447) would have concluded that the table was wrong; it now computes and prints the DerSimonian–Laird estimate for all three remaining subsets. And the numbers in this README had drifted from the shipped `v9` grid (MDE 0.0727/0.2105/0.3222 against 0.0716/0.2117/0.3239) and still used the long-version table numbers; both are corrected above.

---

## Script → output map

| Script | Output | Used in |
|---|---|---|
| `00_build_objects.R` | `objects_rebuilt/{denv,zika}_clean.rds` | all downstream |
| `35_rpm_models.R` | `v4_calibrations_rpm.tsv`, `v4_meta_analysis_rpm.tsv`, `v4_per_plate_appendix_rpm.tsv`, `v4_variance_rpm.tsv`, `v4_random_slope_rpm.tsv` | Tables 1–3, Fig 2 |
| `36_rpm_power_sim.R` | `v4_plate_power_icc_rpm.tsv` (3 000 replicates, superseded) | audit trail |
| `36b_power_ns20k.R` | `v9_power_icc_rpm_nsim20000.tsv` (20 000 replicates) | Table 2 (k80, PSP numbering), Fig 2A |
| `37_fig_rpm.R` | `Fig9_plate_power_rpm.png`, `Fig10_within_plate_forest_rpm.png` | Figs 1–2 |
| `38_well_position_rpm.R` | `v4_well_position_rpm.tsv` | plate–condition collinearity |
| `39_gene_level.R` | `v5_gene_level.tsv`, `v5_gene_level_summary.tsv`, `Fig11_gene_level_rpm.png` | transcriptome-wide pass, Fig 3 |
| `40_vw_sensitivity.R` | `v5_vw_sensitivity.tsv` | robustness to within-plate variance |
| `41_p1_plate_confounding.R` | (console) | plate–condition collinearity |
| `42_p1_within_plate_genes.R` | `v6_p1_within_plate_genes.tsv` | earlier P1 pass |
| `43_gene_level_grading.R` | `v7_gene_level_within_plate.tsv/.rds`, `v7_grade_summary.tsv` | Table 3, Fig 4 |
| `44_fig_grading.R` | `Fig12_gene_level_grading.png` | Fig 4 |
| `45_plate_overlap_clean.R` | `v8_plate_overlap_{denv,zika}.tsv` | plate–condition collinearity |
| `46_veev_probe.py` | `x_veev_probe.tsv` (loose QC, not reported) | audit trail |
| `47_veev_strict.py` | `x_veev_strict.tsv` | Table S4 |
| `47_core_recheck.R` | console: recomputation of Tables 1–5 | verification step |
| `48_gene_survival_icc.R` | console: quintile survival rates, logistic ORs | survival by SE ratio, abstract |
| `build_manuscript.py` | `manuscript/01_…docx`, `02_…docx`, `06_…docx` | rebuilds the submitted manuscript, supplementary tables and table file from `tables/` |

Manuscript tables map to these outputs as follows (numbering of the submitted short manuscript; the earlier long version used Tables 1–6 plus Fig 1–4):

- **Table 1** (plate-level meta-analysis) ← `v4_meta_analysis_rpm.tsv` (four cell subsets)
- **Table 2** (k80 and MDE) ← `v9_power_icc_rpm_nsim20000.tsv`
- **Table 3** (four-tier grading) ← `v7_grade_summary.tsv` and `v7_gene_level_within_plate.tsv`
- **Table S1** (per-plate slopes) ← `v4_per_plate_appendix_rpm.tsv` (11 plates); the supplementary table is generated from this file, plate identifiers included
- **Table S2** (random intercept vs random slope) ← `v4_random_slope_rpm.tsv`
- **Table S3** (12 highlighted genes) ← `v7_gene_level_within_plate.tsv`
- **Table S4** (VEEV direction check) ← `x_veev_strict.tsv`

`tables/` and `figures/` in this repository contain the exact files behind the submitted numbers.

### Legacy exploratory scripts (01–34)

Scripts `01`–`34` document the audit trail: object assembly from the internal `reanalysis_v2` bundle, QC checks, cluster-based analyses that were later discarded, the first (superseded) plate-count simulation, and the raw-read depth sensitivity. Several of them write `v3_*` intermediate tables that are **not** part of the manuscript and are not shipped here. Nothing in the Results section depends on them.

---

## Reading the numbers

- **Load definition.** Primary: viral reads per million host transcripts, `log1p(viral_load / nCount_RNA * 1e6)`. Raw viral read counts are used only as a sensitivity analysis, because they are confounded with sequencing depth and plate.
- **Collinearity.** The 12 DENV plates map one-to-one onto "time × MOI"; plate variance cannot be separated from condition variance. Time and MOI are therefore never entered as plate-level fixed effects.
- **ICC is a design input, not a finding.** All four bootstrap intervals for τ² include zero, so ICC is read as a point value (0–0.80 DENV, 0–0.95 ZIKA) that parameterises the threshold curve.
- **`I²` with 3–8 plates is biased upward**; the four-tier grading uses it only as a tier criterion, never as a measured quantity.
- **Two denominators.** 19,469 genes are tested in the ≥5 subset (transcriptome-wide pass); 21,093 over all cells (four-tier grading pass). 19,469 ⊂ 21,093, and the two percentages must not be mixed.
- **Two cluster-robust standard errors, one estimator.** `se_cr0` in `v5_gene_level.tsv` (`v4_calibrations_rpm.tsv`, `v4_meta_analysis_rpm.tsv`) is CR0 without finite-cluster correction. The value quoted for HMGB1 in §4.2 and drawn in Figure 1 is the `sandwich::vcovCL` default, which multiplies CR0 by √(k/(k − 1)) with k = 8 plates, i.e. × 1.069: 0.0364 × 1.069 = 0.0390, and p moves from 0.0717 to 0.093. The transcriptome-wide ratios in §5 (median 1.07 over 19,469 genes, 1.18 over 15,438, HMGB1 4.90) are computed on the **unadjusted** CR0, so they can be reproduced from `se_cr0` directly; §4.2 and §5 therefore differ by that known factor and by nothing else.

---

## Reproducibility notes

- Simulation seeds are fixed (`set.seed(20261121)` in `35`, `seed = 20261122` in every grid cell of `36b`); each grid cell of the reported threshold table uses **20 000** repetitions (`36b_power_ns20k.R` → `v9_power_icc_rpm_nsim20000.tsv`). An earlier 3 000-replicate grid (`36_rpm_power_sim.R` → `v4_plate_power_icc_rpm.tsv`) is superseded and kept only for the audit trail; its plate grid also lacks k = 5, so it cannot return the k80 of the high-ICC design. `36b` is deterministic: a rerun reproduces `v9_power_icc_rpm_nsim20000.tsv` byte for byte.
- k80 in the paper is the **first grid point** whose identifiability reaches 0.80, without interpolation (32, 14 and 5 plates at ICC 0.50, 0.6537 and 0.8660); `k80()` in `R/k80.R` also returns an interpolated value, which is not the reported one.
- Plate identifiers are the 10-digit barcode (`1001700602`); cell names carry a leading `X` and a well suffix (`X1001700602_A1`) that the scripts strip, so `v4_per_plate_appendix_rpm.tsv` and Table S1 show the bare barcode.
- All intermediate results are plain TSV; every point in Figures 1–4 can be traced back to a row of the corresponding table.
- All four figures are rendered at 600 dpi: Figures 1–2 by `37_fig_rpm.R`, Figure 3 by `39_gene_level.R`, Figure 4 by `44_fig_grading.R`. Re-running any of them reproduces the shipped PNG at the same resolution.
- Manuscripts are rebuilt from the shipped tables and figures, not from a separate copy of the numbers, so a corrected table propagates on the next run:
  - `python scripts/build_manuscript.py` writes `manuscript/01_Manuscript_BIB_PSP.docx` (the submitted text), `02_Supplementary_Tables_S1-S4.docx` and `06_Tables_BIB_PSP.docx`, and prints the body word count and abstract length. It reads `tables/v4_per_plate_appendix_rpm.tsv` for Table S1, so run the pipeline first.
  - Set `PLATE_ID_ROOT` to build into a different checkout; without it the script uses its own repository root.
  - The earlier long-format Chinese and English builders (`build_paper_*.py`) were removed: they produced pre-rpm layouts, a single-author title block and `v3_*` tables that no longer exist, so rebuilding from them would not reproduce the submitted files. `build_draft_cn.py` is kept as the earlier Chinese draft generator; it is not the submitted text.

## Citation

See `CITATION.cff`. If you use the diagnostic, please cite the manuscript (DOI to be added on acceptance) and the underlying data paper (Hsu et al., eLife 32942).

## License

Code: MIT (`LICENSE`). Figures and tables derived from the eLife supplement remain subject to the original CC BY 4.0 licence.
