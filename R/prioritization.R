# R/prioritization.R
# Composite score-based candidate prioritization
# Integrates IC50, efficacy, selectivity, DEG overlap, and protein overlap
# Author: Shivani Patel

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
  library(tidyr)
})

# ── Min-max normalisation ─────────────────────────────────────────────────────
minmax <- function(x) {
  r <- range(x, na.rm = TRUE)
  if (diff(r) == 0) return(rep(0.5, length(x)))
  (x - r[1]) / (r[2] - r[1])
}

# ── Compute composite score ───────────────────────────────────────────────────
prioritize_candidates <- function(hits, omics, weights, top_n = 20,
                                   outdir = "results/prioritization") {

  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  overlap <- omics$overlap
  if (is.null(overlap) || nrow(overlap) == 0) overlap <- hits

  df <- overlap %>%
    mutate(
      # Potency: lower IC50 → higher score (invert + normalise)
      potency_score    = minmax(-log10(pmax(ic50_uM, 1e-6))),

      # Efficacy: higher max inhibition → higher score
      efficacy_score   = minmax(efficacy_pct),

      # Curve quality: R² proxy for reliability
      quality_score    = minmax(replace_na(r_squared, 0)),

      # Omics overlap scores (0 if columns absent)
      deg_score        = if ("n_deg_targets" %in% colnames(.))
                           minmax(replace_na(n_deg_targets, 0)) else 0,
      protein_score    = if ("n_protein_targets" %in% colnames(.))
                           minmax(replace_na(n_protein_targets, 0)) else 0,

      # Composite weighted score
      composite_score  = (
        weights$ic50_score        * potency_score  +
        weights$efficacy_score    * efficacy_score +
        weights$selectivity_score * quality_score  +
        weights$deg_overlap       * deg_score      +
        weights$protein_overlap   * protein_score
      ),

      rank = rank(-composite_score)
    ) %>%
    arrange(composite_score %>% desc()) %>%
    head(top_n)

  write.table(df %>% select(-any_of("fit_object")),
    file.path(outdir, "ranked_candidates.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE)

  cat(sprintf("    Top candidate: %s (score = %.3f, IC50 = %.4f µM)\n",
              df$compound_id[1], df$composite_score[1], df$ic50_uM[1]))

  # ── Lollipop chart ────────────────────────────────────────────────────────
  p <- df %>%
    mutate(compound_id = factor(compound_id, levels = rev(compound_id))) %>%
    ggplot(aes(x = composite_score, y = compound_id)) +
    geom_segment(aes(x = 0, xend = composite_score,
                     y = compound_id, yend = compound_id),
                 colour = "grey70", linewidth = 0.6) +
    geom_point(aes(colour = ic50_uM, size = efficacy_pct)) +
    scale_colour_gradientn(
      colours  = c("#e63946", "#f4a261", "#2a9d8f"),
      trans    = "log10",
      name     = "IC50 (µM)"
    ) +
    scale_size_continuous(range = c(2, 6), name = "Efficacy (%)") +
    labs(title    = "Top Ranked Candidates — Composite Prioritization Score",
         subtitle = sprintf("Top %d of %d hits", top_n, nrow(hits)),
         x        = "Composite Score",
         y        = NULL) +
    theme_classic(base_size = 11) +
    theme(axis.text.y = element_text(size = 8))

  ggsave(file.path(outdir, "ranked_candidates_lollipop.pdf"),
         p, width = 9, height = max(5, top_n * 0.35))

  # ── Score component heatmap ────────────────────────────────────────────────
  score_mat <- df %>%
    select(compound_id, potency_score, efficacy_score,
           quality_score, deg_score, protein_score, composite_score) %>%
    tibble::column_to_rownames("compound_id") %>%
    as.matrix()

  colnames(score_mat) <- c("Potency", "Efficacy", "Curve Quality",
                            "DEG Overlap", "Protein Overlap", "Composite")

  pdf(file.path(outdir, "score_heatmap.pdf"),
      width = 8, height = max(4, top_n * 0.3))
  pheatmap(
    score_mat,
    cluster_rows     = TRUE,
    cluster_cols     = FALSE,
    scale            = "none",
    color            = colorRampPalette(c("#f8f9fa", "#2a9d8f"))(100),
    border_color     = "white",
    fontsize_row     = 8,
    fontsize_col     = 10,
    main             = "Candidate Prioritization Score Components",
    display_numbers  = TRUE,
    number_format    = "%.2f",
    number_color     = "grey20",
    fontsize_number  = 6
  )
  dev.off()

  return(df)
}
