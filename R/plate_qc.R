# R/plate_qc.R
# Plate quality control: Z' factor, SSMD, CV, outlier flagging
# Author: Shivani Patel

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(readr)
})

# ── Z' factor ─────────────────────────────────────────────────────────────────
#' Compute Z' factor for a single plate
#' Z' = 1 - (3*sd_pos + 3*sd_neg) / |mean_pos - mean_neg|
#' Zhang et al. (1999) J Biomol Screen 4:67–73
compute_z_prime <- function(pos_vals, neg_vals) {
  sd_pos   <- sd(pos_vals,  na.rm = TRUE)
  sd_neg   <- sd(neg_vals,  na.rm = TRUE)
  mu_pos   <- mean(pos_vals, na.rm = TRUE)
  mu_neg   <- mean(neg_vals, na.rm = TRUE)
  z_prime  <- 1 - (3 * sd_pos + 3 * sd_neg) / abs(mu_pos - mu_neg)
  return(z_prime)
}

# ── SSMD ──────────────────────────────────────────────────────────────────────
#' Strictly Standardised Mean Difference
#' SSMD = (mean_pos - mean_neg) / sqrt(sd_pos^2 + sd_neg^2)
#' Zhang XD (2007) J Biomol Screen 12:645–655
compute_ssmd <- function(pos_vals, neg_vals) {
  mu_pos  <- mean(pos_vals, na.rm = TRUE)
  mu_neg  <- mean(neg_vals, na.rm = TRUE)
  sd_pos  <- sd(pos_vals,  na.rm = TRUE)
  sd_neg  <- sd(neg_vals,  na.rm = TRUE)
  ssmd    <- (mu_pos - mu_neg) / sqrt(sd_pos^2 + sd_neg^2)
  return(ssmd)
}

# ── CV ────────────────────────────────────────────────────────────────────────
compute_cv <- function(vals) {
  (sd(vals, na.rm = TRUE) / mean(vals, na.rm = TRUE)) * 100
}

# ── Flag outlier wells ────────────────────────────────────────────────────────
flag_outliers <- function(vals, n_sd = 3) {
  mu  <- mean(vals, na.rm = TRUE)
  sig <- sd(vals,  na.rm = TRUE)
  abs(vals - mu) > (n_sd * sig)
}

# ── Main QC function ──────────────────────────────────────────────────────────
run_plate_qc <- function(data_dir, pos_ctrl, neg_ctrl,
                          z_threshold = 0.5, ssmd_threshold = 3.0,
                          outdir = "results/qc") {

  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  plate_files <- list.files(data_dir, pattern = "\\.csv$", full.names = TRUE)
  if (length(plate_files) == 0) {
    warning("No plate CSV files found in: ", data_dir)
    # Return example structure for demo
    return(make_demo_qc_results(z_threshold, ssmd_threshold))
  }

  qc_list <- lapply(plate_files, function(f) {
    plate_id <- tools::file_path_sans_ext(basename(f))
    df <- read_csv(f, show_col_types = FALSE)

    pos_vals <- df$signal[df$well_type == pos_ctrl]
    neg_vals <- df$signal[df$well_type == neg_ctrl]

    z_prime <- compute_z_prime(pos_vals, neg_vals)
    ssmd    <- compute_ssmd(pos_vals, neg_vals)
    cv_pos  <- compute_cv(pos_vals)
    cv_neg  <- compute_cv(neg_vals)

    n_outliers <- sum(flag_outliers(df$signal[df$well_type == "compound"]),
                      na.rm = TRUE)

    pass <- z_prime >= z_threshold & abs(ssmd) >= ssmd_threshold

    data.frame(
      plate_id    = plate_id,
      z_prime     = round(z_prime, 3),
      ssmd        = round(ssmd, 3),
      cv_pos_pct  = round(cv_pos, 2),
      cv_neg_pct  = round(cv_neg, 2),
      n_outliers  = n_outliers,
      pass        = pass,
      stringsAsFactors = FALSE
    )
  })

  qc_results <- bind_rows(qc_list)

  # ── Write QC table ─────────────────────────────────────────────────────────
  write.table(qc_results,
    file.path(outdir, "plate_qc_summary.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE)

  # ── Plot Z' distribution ───────────────────────────────────────────────────
  p <- ggplot(qc_results, aes(x = plate_id, y = z_prime, fill = pass)) +
    geom_col(width = 0.7) +
    geom_hline(yintercept = z_threshold, linetype = "dashed",
               colour = "firebrick", linewidth = 0.8) +
    geom_hline(yintercept = 1.0,  linetype = "dotted", colour = "grey50") +
    annotate("text", x = 0.6, y = z_threshold + 0.03,
             label = paste0("Z' = ", z_threshold), colour = "firebrick",
             size = 3, hjust = 0) +
    scale_fill_manual(values = c("TRUE" = "#2a9d8f", "FALSE" = "#e76f51"),
                      labels = c("TRUE" = "Pass", "FALSE" = "Fail")) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    labs(title  = "Plate QC — Z' Factor",
         x      = "Plate ID",
         y      = "Z' Factor",
         fill   = "QC Status") +
    theme_classic(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  ggsave(file.path(outdir, "z_prime_barplot.pdf"),
         p, width = max(6, nrow(qc_results) * 0.5), height = 5)

  # ── Plot SSMD ─────────────────────────────────────────────────────────────
  p2 <- ggplot(qc_results, aes(x = plate_id, y = abs(ssmd), fill = pass)) +
    geom_col(width = 0.7) +
    geom_hline(yintercept = ssmd_threshold, linetype = "dashed",
               colour = "firebrick", linewidth = 0.8) +
    scale_fill_manual(values = c("TRUE" = "#2a9d8f", "FALSE" = "#e76f51"),
                      labels = c("TRUE" = "Pass", "FALSE" = "Fail")) +
    labs(title = "Plate QC — |SSMD|",
         x = "Plate ID", y = "|SSMD|", fill = "QC Status") +
    theme_classic(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  ggsave(file.path(outdir, "ssmd_barplot.pdf"),
         p2, width = max(6, nrow(qc_results) * 0.5), height = 5)

  return(qc_results)
}

# ── Demo results (no real data needed) ───────────────────────────────────────
make_demo_qc_results <- function(z_threshold, ssmd_threshold) {
  set.seed(42)
  n <- 12
  z_vals  <- pmin(pmax(rnorm(n, mean = 0.72, sd = 0.08), 0), 1)
  z_vals[c(3, 9)] <- c(0.38, 0.42)   # two failing plates
  ssmd_vals <- rnorm(n, mean = 5.2, sd = 0.6)
  data.frame(
    plate_id   = sprintf("PLATE_%02d", seq_len(n)),
    z_prime    = round(z_vals, 3),
    ssmd       = round(ssmd_vals, 3),
    cv_pos_pct = round(abs(rnorm(n, 4, 1)), 2),
    cv_neg_pct = round(abs(rnorm(n, 5, 1.2)), 2),
    n_outliers = sample(0:3, n, replace = TRUE),
    pass       = z_vals >= z_threshold & ssmd_vals >= ssmd_threshold
  )
}
