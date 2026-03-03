#!/usr/bin/env Rscript
# run_pipeline.R
# HTS Drug Screening Analysis Pipeline
# Proximity-based drug discovery: PROTACs & molecular glues
#
# Pipeline:
#   Plate QC (Z' factor / SSMD)
#   → 4PL Dose-Response Fitting
#   → IC50 Estimation (95% CI)
#   → Hit Identification
#   → Transcriptomic + Proteomic Integration
#   → Composite Prioritization Score
#   → Ranked Candidate List
#
# Author: Shivani Patel

suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
})

# ── CLI ───────────────────────────────────────────────────────────────────────
option_list <- list(
  make_option("--config",   type = "character", default = "config/config.yaml",
              help = "Path to config YAML [default: %default]"),
  make_option("--outdir",   type = "character", default = "results",
              help = "Output directory [default: %default]"),
  make_option("--steps",    type = "character", default = "all",
              help = "Comma-separated steps to run: qc,dose_response,hits,integration,prioritize,report [default: all]"),
  make_option("--verbose",  action = "store_true", default = FALSE)
)
opt <- parse_args(OptionParser(option_list = option_list))

cfg   <- yaml::read_yaml(opt$config)
steps <- if (opt$steps == "all") {
  c("qc", "dose_response", "hits", "integration", "prioritize", "report")
} else {
  strsplit(opt$steps, ",")[[1]]
}

dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

cat("\n╔══════════════════════════════════════════════════════╗\n")
cat("║   HTS Drug Screening Analysis Pipeline              ║\n")
cat("║   Proximity-based Drug Discovery                    ║\n")
cat("╚══════════════════════════════════════════════════════╝\n\n")

# ── Source modules ────────────────────────────────────────────────────────────
source("R/plate_qc.R")
source("R/dose_response.R")
source("R/hit_identification.R")
source("R/omics_integration.R")
source("R/prioritization.R")
source("R/reporting.R")
source("R/utils.R")

# ── Step 1: Plate QC ──────────────────────────────────────────────────────────
if ("qc" %in% steps) {
  cat("── STEP 1: Plate QC (Z' factor + SSMD) ─────────────────\n")
  qc_results <- run_plate_qc(
    data_dir   = cfg$data$screening_dir,
    pos_ctrl   = cfg$controls$positive,
    neg_ctrl   = cfg$controls$negative,
    z_threshold = cfg$qc$z_prime_threshold,
    ssmd_threshold = cfg$qc$ssmd_threshold,
    outdir     = file.path(opt$outdir, "qc")
  )
  cat(sprintf("  Plates passing QC: %d / %d\n",
              sum(qc_results$pass), nrow(qc_results)))
  saveRDS(qc_results, file.path(opt$outdir, "qc", "qc_results.rds"))
}

# ── Step 2: Dose-Response Fitting ─────────────────────────────────────────────
if ("dose_response" %in% steps) {
  cat("\n── STEP 2: 4PL Dose-Response Curve Fitting ─────────────\n")
  qc_results <- readRDS(file.path(opt$outdir, "qc", "qc_results.rds"))
  dr_results <- run_dose_response(
    data_dir      = cfg$data$screening_dir,
    passing_plates = qc_results$plate_id[qc_results$pass],
    model         = cfg$dose_response$model,      # LL.4 (4PL) or LL.5 (5PL)
    ci_level      = cfg$dose_response$ci_level,
    outdir        = file.path(opt$outdir, "dose_response")
  )
  cat(sprintf("  Compounds fitted: %d\n", nrow(dr_results)))
  saveRDS(dr_results, file.path(opt$outdir, "dose_response", "dr_results.rds"))
}

# ── Step 3: Hit Identification ────────────────────────────────────────────────
if ("hits" %in% steps) {
  cat("\n── STEP 3: Hit Identification ───────────────────────────\n")
  dr_results <- readRDS(file.path(opt$outdir, "dose_response", "dr_results.rds"))
  hits <- identify_hits(
    dr_results    = dr_results,
    ic50_max      = cfg$hits$ic50_max_uM,
    efficacy_min  = cfg$hits$efficacy_min_pct,
    hill_range    = cfg$hits$hill_slope_range,
    outdir        = file.path(opt$outdir, "hits")
  )
  cat(sprintf("  Hits identified: %d\n", nrow(hits)))
  saveRDS(hits, file.path(opt$outdir, "hits", "hits.rds"))
}

# ── Step 4: Omics Integration ─────────────────────────────────────────────────
if ("integration" %in% steps) {
  cat("\n── STEP 4: Transcriptomic + Proteomic Integration ───────\n")
  hits <- readRDS(file.path(opt$outdir, "hits", "hits.rds"))
  omics <- integrate_omics(
    hits          = hits,
    rnaseq_dir    = cfg$data$rnaseq_dir,
    proteomics_dir = cfg$data$proteomics_dir,
    metadata      = cfg$data$metadata,
    deg_alpha     = cfg$integration$deg_alpha,
    lfc_threshold = cfg$integration$lfc_threshold,
    outdir        = file.path(opt$outdir, "integration")
  )
  saveRDS(omics, file.path(opt$outdir, "integration", "omics_results.rds"))
}

# ── Step 5: Candidate Prioritization ─────────────────────────────────────────
if ("prioritize" %in% steps) {
  cat("\n── STEP 5: Composite Prioritization Score ───────────────\n")
  hits  <- readRDS(file.path(opt$outdir, "hits", "hits.rds"))
  omics <- readRDS(file.path(opt$outdir, "integration", "omics_results.rds"))
  ranked <- prioritize_candidates(
    hits          = hits,
    omics         = omics,
    weights       = cfg$prioritization$weights,
    top_n         = cfg$prioritization$top_n,
    outdir        = file.path(opt$outdir, "prioritization")
  )
  cat(sprintf("  Top candidates: %d\n", nrow(ranked)))
  write.table(ranked,
    file.path(opt$outdir, "prioritization", "ranked_candidates.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE)
}

# ── Step 6: Report ────────────────────────────────────────────────────────────
if ("report" %in% steps) {
  cat("\n── STEP 6: Generating HTML Report ──────────────────────\n")
  generate_report(
    outdir = opt$outdir,
    config = cfg
  )
}

cat("\n✓ Pipeline complete. Results in:", opt$outdir, "\n\n")
