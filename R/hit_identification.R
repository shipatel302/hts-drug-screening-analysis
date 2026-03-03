# R/hit_identification.R
# Hit identification from dose-response results
# Author: Shivani Patel

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
})

# ── Identify hits ─────────────────────────────────────────────────────────────
identify_hits <- function(dr_results, ic50_max = 10, efficacy_min = 50,
                           hill_range = c(0.5, 5.0), r2_min = 0.85,
                           outdir = "results/hits") {

  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  hits <- dr_results %>%
    filter(
      converged      == TRUE,
      !is.na(ic50_uM),
      ic50_uM        >  0,
      ic50_uM        <= ic50_max,
      efficacy_pct   >= efficacy_min,
      hill_slope     >= hill_range[1],
      hill_slope     <= hill_range[2],
      r_squared      >= r2_min
    ) %>%
    mutate(
      hit_tier = case_when(
        ic50_uM <= 0.1  ~ "Tier1_sub100nM",
        ic50_uM <= 1.0  ~ "Tier2_sub1uM",
        ic50_uM <= 10.0 ~ "Tier3_sub10uM",
        TRUE            ~ "Non-hit"
      ),
      potency_rank = rank(ic50_uM)
    ) %>%
    arrange(ic50_uM)

  write.table(hits %>% select(-any_of("fit_object")),
    file.path(outdir, "hits_table.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE)

  # ── Hit summary stats ──────────────────────────────────────────────────────
  summary_df <- hits %>%
    group_by(hit_tier) %>%
    summarise(n = n(), median_ic50 = median(ic50_uM), .groups = "drop")

  write.table(summary_df,
    file.path(outdir, "hit_tier_summary.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE)

  cat(sprintf("    Tier 1 (<100 nM):  %d\n", sum(hits$hit_tier == "Tier1_sub100nM")))
  cat(sprintf("    Tier 2 (<1 µM):    %d\n", sum(hits$hit_tier == "Tier2_sub1uM")))
  cat(sprintf("    Tier 3 (<10 µM):   %d\n", sum(hits$hit_tier == "Tier3_sub10uM")))

  # ── Scatter: IC50 vs Efficacy ───────────────────────────────────────────────
  plot_data <- dr_results %>%
    filter(!is.na(ic50_uM), ic50_uM > 0, converged) %>%
    mutate(is_hit = compound_id %in% hits$compound_id)

  top_labels <- hits %>% head(10)

  p <- ggplot(plot_data, aes(x = log10(ic50_uM), y = efficacy_pct,
                              colour = is_hit)) +
    geom_point(aes(size = r_squared), alpha = 0.7) +
    geom_vline(xintercept = log10(10), linetype = "dashed",
               colour = "grey40", linewidth = 0.6) +
    geom_hline(yintercept = 50, linetype = "dashed",
               colour = "grey40", linewidth = 0.6) +
    geom_text_repel(
      data = top_labels,
      aes(x = log10(ic50_uM), y = efficacy_pct, label = compound_id),
      size = 2.8, max.overlaps = 15, colour = "#264653"
    ) +
    scale_colour_manual(values = c("TRUE" = "#e76f51", "FALSE" = "#adb5bd"),
                        labels = c("TRUE" = "Hit", "FALSE" = "Non-hit")) +
    scale_size_continuous(range = c(1.5, 4), name = "R²") +
    scale_x_continuous(
      breaks = -3:2,
      labels = c("0.001", "0.01", "0.1", "1", "10", "100")
    ) +
    annotate("rect", xmin = -Inf, xmax = log10(10),
             ymin = 50, ymax = Inf,
             fill = "#e76f51", alpha = 0.05) +
    labs(title  = "Hit Identification — IC50 vs Efficacy",
         x      = "IC50 (µM)",
         y      = "Max Inhibition (%)",
         colour = NULL) +
    theme_classic(base_size = 12) +
    theme(legend.position = "top")

  ggsave(file.path(outdir, "hit_scatter.pdf"), p, width = 8, height = 6)

  # ── Tier barplot ──────────────────────────────────────────────────────────
  p2 <- ggplot(summary_df, aes(x = hit_tier, y = n,
                                 fill = hit_tier)) +
    geom_col(width = 0.6) +
    geom_text(aes(label = n), vjust = -0.5, size = 4) +
    scale_fill_manual(values = c(
      Tier1_sub100nM = "#e63946",
      Tier2_sub1uM   = "#f4a261",
      Tier3_sub10uM  = "#2a9d8f"
    )) +
    labs(title = "Hit Tier Distribution",
         x = NULL, y = "Number of Compounds") +
    theme_classic(base_size = 12) +
    theme(legend.position = "none")

  ggsave(file.path(outdir, "hit_tier_barplot.pdf"), p2, width = 6, height = 5)

  return(hits)
}
