# R/dose_response.R
# 4-parameter log-logistic dose-response curve fitting
# IC50 estimation with 95% CI using the {drc} package
# Author: Shivani Patel

suppressPackageStartupMessages({
  library(drc)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
})

# ── Fit 4PL model for one compound ───────────────────────────────────────────
#' 4-parameter log-logistic model (Hill equation):
#' f(x) = c + (d - c) / (1 + (x / e)^b)
#'   b = Hill slope
#'   c = lower asymptote (min response)
#'   d = upper asymptote (max response)
#'   e = EC50/IC50 (inflection point)
fit_4pl <- function(conc, response, compound_id, robust = TRUE) {
  tryCatch({
    fit <- drm(
      response ~ conc,
      fct       = LL.4(names = c("Hill", "Lower", "Upper", "IC50")),
      robust    = if (robust) "median" else "mean",
      control   = drmc(errorm = FALSE, noMessage = TRUE)
    )

    coefs <- coef(fit)
    ic50  <- coefs["IC50:(Intercept)"]
    hill  <- coefs["Hill:(Intercept)"]
    lower <- coefs["Lower:(Intercept)"]
    upper <- coefs["Upper:(Intercept)"]

    # 95% CI on IC50
    ci <- tryCatch(
      confint(fit, level = 0.95)["IC50:(Intercept)", ],
      error = function(e) c(NA_real_, NA_real_)
    )

    # Efficacy = max inhibition (normalized)
    efficacy <- upper - lower

    # R-squared (pseudo)
    fitted_vals <- fitted(fit)
    ss_res  <- sum((response - fitted_vals)^2, na.rm = TRUE)
    ss_tot  <- sum((response - mean(response, na.rm = TRUE))^2, na.rm = TRUE)
    r2      <- 1 - ss_res / ss_tot

    data.frame(
      compound_id = compound_id,
      ic50_uM     = round(ic50, 4),
      ic50_ci_lo  = round(ci[1], 4),
      ic50_ci_hi  = round(ci[2], 4),
      hill_slope  = round(hill, 3),
      lower_asymp = round(lower, 3),
      upper_asymp = round(upper, 3),
      efficacy_pct = round(efficacy, 2),
      r_squared   = round(r2, 4),
      fit_object  = I(list(fit)),
      converged   = TRUE,
      stringsAsFactors = FALSE
    )
  }, error = function(e) {
    data.frame(
      compound_id  = compound_id,
      ic50_uM      = NA_real_,
      ic50_ci_lo   = NA_real_,
      ic50_ci_hi   = NA_real_,
      hill_slope   = NA_real_,
      lower_asymp  = NA_real_,
      upper_asymp  = NA_real_,
      efficacy_pct = NA_real_,
      r_squared    = NA_real_,
      fit_object   = I(list(NULL)),
      converged    = FALSE,
      stringsAsFactors = FALSE
    )
  })
}

# ── Run dose-response across all compounds ────────────────────────────────────
run_dose_response <- function(data_dir, passing_plates, model = "LL.4",
                               ci_level = 0.95, outdir = "results/dose_response") {

  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  dir.create(file.path(outdir, "curves"), showWarnings = FALSE)

  # Load data or generate demo
  dr_data <- load_dr_data(data_dir, passing_plates)

  compounds <- unique(dr_data$compound_id)
  cat(sprintf("  Fitting dose-response for %d compounds...\n", length(compounds)))

  results_list <- lapply(compounds, function(cmpd) {
    df <- dr_data %>% filter(compound_id == cmpd) %>%
      arrange(concentration_uM)

    if (nrow(df) < 4 || length(unique(df$concentration_uM)) < 4) return(NULL)

    fit_res <- fit_4pl(
      conc        = df$concentration_uM,
      response    = df$pct_inhibition,
      compound_id = cmpd
    )

    # ── Per-compound curve plot ─────────────────────────────────────────────
    if (!is.null(fit_res$fit_object[[1]]) && fit_res$converged) {
      plot_dr_curve(fit_res, df, outdir = file.path(outdir, "curves"))
    }

    fit_res$fit_object <- NULL   # drop model object before binding
    fit_res
  })

  dr_results <- bind_rows(Filter(Negate(is.null), results_list))

  # ── Summary table ──────────────────────────────────────────────────────────
  write.table(
    dr_results %>% select(-any_of("fit_object")),
    file.path(outdir, "dose_response_summary.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

  # ── IC50 distribution plot ─────────────────────────────────────────────────
  p <- dr_results %>%
    filter(!is.na(ic50_uM), ic50_uM > 0) %>%
    ggplot(aes(x = log10(ic50_uM))) +
    geom_histogram(bins = 30, fill = "#264653", colour = "white", linewidth = 0.3) +
    geom_vline(xintercept = log10(10), linetype = "dashed",
               colour = "firebrick", linewidth = 0.8) +
    annotate("text", x = log10(10) + 0.1, y = Inf,
             label = "10 µM cutoff", colour = "firebrick",
             vjust = 2, hjust = 0, size = 3.5) +
    scale_x_continuous(
      breaks = -3:2,
      labels = c("0.001", "0.01", "0.1", "1", "10", "100")
    ) +
    labs(title = "IC50 Distribution",
         x     = "IC50 (µM)",
         y     = "Count") +
    theme_classic(base_size = 12)

  ggsave(file.path(outdir, "ic50_distribution.pdf"), p, width = 7, height = 5)

  return(dr_results)
}

# ── Per-compound curve plot ───────────────────────────────────────────────────
plot_dr_curve <- function(fit_res, raw_data, outdir) {
  cmpd <- fit_res$compound_id
  conc_range <- range(raw_data$concentration_uM, na.rm = TRUE)
  conc_seq   <- 10^seq(log10(conc_range[1]) - 0.5,
                        log10(conc_range[2]) + 0.5, length.out = 200)

  # Predict from 4PL
  pred <- data.frame(
    concentration_uM = conc_seq,
    pct_inhibition   = fit_4pl_predict(
      conc   = conc_seq,
      hill   = fit_res$hill_slope,
      lower  = fit_res$lower_asymp,
      upper  = fit_res$upper_asymp,
      ic50   = fit_res$ic50_uM
    )
  )

  ic50_label <- sprintf("IC50 = %.3f µM\n95%% CI [%.3f, %.3f]\nR² = %.3f",
    fit_res$ic50_uM, fit_res$ic50_ci_lo, fit_res$ic50_ci_hi, fit_res$r_squared)

  p <- ggplot() +
    geom_ribbon(data = pred,
                aes(x = concentration_uM,
                    ymin = pmax(pct_inhibition - 5, 0),
                    ymax = pmin(pct_inhibition + 5, 100)),
                fill = "#2a9d8f", alpha = 0.15) +
    geom_line(data = pred,
              aes(x = concentration_uM, y = pct_inhibition),
              colour = "#2a9d8f", linewidth = 1) +
    geom_point(data = raw_data,
               aes(x = concentration_uM, y = pct_inhibition),
               size = 2.5, colour = "#264653") +
    geom_vline(xintercept = fit_res$ic50_uM,
               linetype = "dashed", colour = "firebrick", linewidth = 0.7) +
    geom_hline(yintercept = 50, linetype = "dotted",
               colour = "grey50", linewidth = 0.5) +
    annotate("text",
             x = fit_res$ic50_uM * 2,
             y = 15,
             label = ic50_label,
             size = 3, hjust = 0, colour = "#264653") +
    scale_x_log10(
      breaks = scales::trans_breaks("log10", function(x) 10^x),
      labels = scales::trans_format("log10", scales::math_format(10^.x))
    ) +
    scale_y_continuous(limits = c(0, 110), breaks = seq(0, 100, 25)) +
    labs(title    = cmpd,
         subtitle = "4-Parameter Log-Logistic Model",
         x        = "Concentration (µM)",
         y        = "% Inhibition") +
    theme_classic(base_size = 12)

  ggsave(
    file.path(outdir, paste0(gsub("[^A-Za-z0-9_-]", "_", cmpd), "_curve.pdf")),
    p, width = 6, height = 5
  )
}

# ── 4PL prediction helper ─────────────────────────────────────────────────────
fit_4pl_predict <- function(conc, hill, lower, upper, ic50) {
  lower + (upper - lower) / (1 + (conc / ic50)^hill)
}

# ── Load DR data or generate demo ─────────────────────────────────────────────
load_dr_data <- function(data_dir, passing_plates) {
  files <- list.files(data_dir, pattern = "dose_response.*\\.csv$",
                       full.names = TRUE, recursive = TRUE)
  if (length(files) > 0) {
    return(bind_rows(lapply(files, read_csv, show_col_types = FALSE)))
  }

  # Demo data — simulates PROTAC/molecular glue screen
  set.seed(123)
  n_compounds <- 48
  concs <- c(0.001, 0.01, 0.1, 1, 10, 100)

  target_genes <- c("BRD4_deg", "IKZF1_deg", "GSPT1_deg", "BCL2_inh",
                     "BTK_inh", "MDM2_inh")
  compound_ids <- c(
    paste0("PROTAC_", sprintf("%03d", seq_len(20))),
    paste0("MOLGLU_", sprintf("%03d", seq_len(16))),
    paste0("CTRL_",   sprintf("%03d", seq_len(12)))
  )

  demo_rows <- lapply(compound_ids, function(cmpd) {
    true_ic50 <- runif(1, 0.01, 50)
    true_hill <- runif(1, 0.8, 2.5)
    true_emax <- runif(1, 40, 100)

    pct_inh <- fit_4pl_predict(concs, true_hill, 0, true_emax, true_ic50) +
      rnorm(length(concs), 0, 3)
    pct_inh <- pmax(pmin(pct_inh, 105), -5)

    data.frame(
      compound_id      = cmpd,
      concentration_uM = concs,
      pct_inhibition   = round(pct_inh, 2),
      plate_id         = sample(passing_plates, 1),
      target_class     = ifelse(grepl("PROTAC", cmpd), "PROTAC",
                         ifelse(grepl("MOLGLU", cmpd), "molecular_glue", "control"))
    )
  })

  bind_rows(demo_rows)
}
