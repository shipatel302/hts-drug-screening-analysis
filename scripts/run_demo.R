#!/usr/bin/env Rscript
# scripts/run_demo.R
# Run the full pipeline on simulated HTS data (no real data needed)
# Author: Shivani Patel
#
# Usage:
#   Rscript scripts/run_demo.R

cat("
╔══════════════════════════════════════════════════════╗
║   HTS Drug Screening — Demo Run                     ║
║   Simulated PROTAC / Molecular Glue Screen          ║
╚══════════════════════════════════════════════════════╝

Running full pipeline on simulated data...
All real data inputs are optional — the pipeline
generates realistic demo data automatically.

")

source("R/utils.R")
check_packages()

source("R/plate_qc.R")
source("R/dose_response.R")
source("R/hit_identification.R")
source("R/omics_integration.R")
source("R/prioritization.R")

library(yaml)
cfg <- yaml::read_yaml("config/config.yaml")

outdir <- "results/demo"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# ── Step 1 ────────────────────────────────────────────────────────────────────
cat("── STEP 1: Plate QC ─────────────────────────────────\n")
qc <- run_plate_qc(
  data_dir       = "data/screening",
  pos_ctrl       = cfg$controls$positive,
  neg_ctrl       = cfg$controls$negative,
  z_threshold    = cfg$qc$z_prime_threshold,
  ssmd_threshold = cfg$qc$ssmd_threshold,
  outdir         = file.path(outdir, "qc")
)
passing <- qc$plate_id[qc$pass]
cat(sprintf("  %d / %d plates pass QC\n", length(passing), nrow(qc)))

# ── Step 2 ────────────────────────────────────────────────────────────────────
cat("\n── STEP 2: Dose-Response Fitting ───────────────────\n")
dr <- run_dose_response(
  data_dir       = "data/screening",
  passing_plates = passing,
  outdir         = file.path(outdir, "dose_response")
)

# ── Step 3 ────────────────────────────────────────────────────────────────────
cat("\n── STEP 3: Hit Identification ──────────────────────\n")
hits <- identify_hits(
  dr_results   = dr,
  ic50_max     = cfg$hits$ic50_max_uM,
  efficacy_min = cfg$hits$efficacy_min_pct,
  hill_range   = cfg$hits$hill_slope_range,
  outdir       = file.path(outdir, "hits")
)

# ── Step 4 ────────────────────────────────────────────────────────────────────
cat("\n── STEP 4: Omics Integration ───────────────────────\n")
omics <- integrate_omics(
  hits           = hits,
  rnaseq_dir     = "data/rnaseq",
  proteomics_dir = "data/proteomics",
  metadata       = cfg$data$metadata,
  outdir         = file.path(outdir, "integration")
)

# ── Step 5 ────────────────────────────────────────────────────────────────────
cat("\n── STEP 5: Candidate Prioritization ───────────────\n")
ranked <- prioritize_candidates(
  hits   = hits,
  omics  = omics,
  weights = cfg$prioritization$weights,
  top_n  = cfg$prioritization$top_n,
  outdir = file.path(outdir, "prioritization")
)

cat(sprintf("\n✓ Demo complete. Results in: %s/\n", outdir))
cat("\nTop 5 ranked candidates:\n")
print(ranked[1:5, c("compound_id", "ic50_uM", "efficacy_pct",
                     "composite_score", "hit_tier")])
