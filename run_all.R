# run_all.R -- run the pipeline in the order used for the manuscript
# usage: Rscript run_all.R            (objects must already exist)
#        Rscript run_all.R --build    (also rebuild objects from the eLife TSVs)
# Set the working directory to the repository root first, or call set_root.R.

args  <- commandArgs(trailingOnly = TRUE)
build <- "--build" %in% args
Rbin  <- file.path(R.home("bin"), "Rscript")

run <- function(script, label) {
  cat("\n>>>", label, "(", script, ")\n")
  t0 <- Sys.time()
  st <- system2(Rbin, script, stdout = TRUE, stderr = TRUE)
  cat(tail(st, 12), sep = "\n")
  cat(sprintf("    done in %.1f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

if (build) run("scripts/00_build_objects.R", "rebuild Seurat objects from public TSVs")

# --- core numbers (Tables 1-3, Fig 2) ---------------------------------------
run("scripts/35_rpm_models.R", "calibrations, meta-analysis, variance decomposition, random slopes")
# --- threshold curve (Table 2, Fig 2A) --------------------------------------
run("scripts/36_rpm_power_sim.R", "k80 / MDE simulation grid, 3 000 replicates  [superseded, audit trail]")
run("scripts/36b_power_ns20k.R",  "k80 / MDE simulation grid, 20 000 replicates -> v9  [slow]")
run("scripts/37_fig_rpm.R", "Figures 1 and 2")
run("scripts/38_well_position_rpm.R", "well-position check (section 3.5)")
# --- whole transcriptome (section 3.4, Fig 3) ------------------------------
run("scripts/39_gene_level.R", "gene-level pass over all expressed genes  [slow]")
run("scripts/40_vw_sensitivity.R", "k80 robustness to within-plate variance")
# --- grading (section 3.8, Table 4, Fig 4) --------------------------------
run("scripts/43_gene_level_grading.R", "four-tier grading of all genes  [slow]")
run("scripts/44_fig_grading.R", "Figure 4")
run("scripts/45_plate_overlap_clean.R", "load / plate / time collinearity")
run("scripts/48_gene_survival_icc.R", "survival by the standard-error ratio and effect size (Section 5)")
# --- independent recomputation (Tables 1-5) -------------------------------
run("scripts/47_core_recheck.R", "recompute main tables from the RDS objects")

cat("\nPython steps (run from the repo root):\n")
cat("  python scripts/46_veev_probe.py   # loose QC probe, audit only\n")
cat("  python scripts/47_veev_strict.py  # strict QC, Table 6 -> tables/x_veev_strict.tsv\n")

cat("\nAll stages finished. Check tables/ and figures/.\n")
cat("Scripts 01-34 are legacy exploration and are not part of the reported results.\n")
