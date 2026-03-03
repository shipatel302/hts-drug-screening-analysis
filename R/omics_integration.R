# R/omics_integration.R
# Transcriptomic (DESeq2) + Proteomic (LFQ) integration with HTS hits
# For proximity-based drug discovery (PROTACs, molecular glues)
# Author: Shivani Patel

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
  library(ggrepel)
})

# ── Main integration function ─────────────────────────────────────────────────
integrate_omics <- function(hits, rnaseq_dir, proteomics_dir, metadata,
                             deg_alpha = 0.05, lfc_threshold = 1.0,
                             outdir = "results/integration") {

  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  dir.create(file.path(outdir, "deseq2"),  showWarnings = FALSE)
  dir.create(file.path(outdir, "lfq"),     showWarnings = FALSE)

  cat("  Running DESeq2 differential expression...\n")
  deg_results <- run_deseq2(
    rnaseq_dir    = rnaseq_dir,
    metadata      = metadata,
    alpha         = deg_alpha,
    lfc_threshold = lfc_threshold,
    outdir        = file.path(outdir, "deseq2")
  )

  cat("  Processing LFQ proteomics...\n")
  lfq_results <- run_lfq_analysis(
    proteomics_dir = proteomics_dir,
    outdir         = file.path(outdir, "lfq")
  )

  cat("  Mapping hits to omics signatures...\n")
  overlap <- map_hits_to_omics(
    hits        = hits,
    deg_results = deg_results,
    lfq_results = lfq_results,
    outdir      = outdir
  )

  return(list(
    deg_results = deg_results,
    lfq_results = lfq_results,
    overlap     = overlap
  ))
}

# ── DESeq2 ───────────────────────────────────────────────────────────────────
run_deseq2 <- function(rnaseq_dir, metadata, alpha, lfc_threshold, outdir) {

  counts_file <- file.path(rnaseq_dir, "counts_matrix.tsv")

  if (!file.exists(counts_file)) {
    return(make_demo_deg_results(alpha, lfc_threshold, outdir))
  }

  counts <- read.table(counts_file, header = TRUE, sep = "\t",
                        row.names = 1, check.names = FALSE)
  meta   <- read.table(metadata, header = TRUE, sep = "\t",
                        row.names = 1)

  shared <- intersect(colnames(counts), rownames(meta))
  counts <- round(counts[, shared])
  meta   <- meta[shared, , drop = FALSE]

  dds <- DESeqDataSetFromMatrix(counts, meta, design = ~ condition)
  dds$condition <- relevel(dds$condition, ref = "vehicle")
  keep <- rowSums(counts(dds) >= 10) >= 2
  dds  <- dds[keep, ]
  dds  <- DESeq(dds)

  res <- lfcShrink(dds, coef = resultsNames(dds)[2], type = "apeglm")
  res_df <- as.data.frame(res) %>%
    tibble::rownames_to_column("gene_id") %>%
    mutate(
      significant = !is.na(padj) & padj < alpha & abs(log2FoldChange) >= lfc_threshold,
      direction   = case_when(
        significant & log2FoldChange > 0 ~ "up",
        significant & log2FoldChange < 0 ~ "down",
        TRUE ~ "ns"
      )
    )

  write.table(res_df, file.path(outdir, "deseq2_results.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)

  plot_volcano(res_df, outdir)
  return(res_df)
}

# ── LFQ proteomics ────────────────────────────────────────────────────────────
run_lfq_analysis <- function(proteomics_dir, outdir) {

  pg_file <- file.path(proteomics_dir, "proteinGroups.txt")

  if (!file.exists(pg_file)) {
    return(make_demo_lfq_results(outdir))
  }

  pg <- read.table(pg_file, header = TRUE, sep = "\t",
                    stringsAsFactors = FALSE)

  # Extract LFQ intensities
  lfq_cols      <- grep("^LFQ.intensity", colnames(pg), value = TRUE)
  treatment_cols <- grep("treated",  lfq_cols, value = TRUE)
  control_cols   <- grep("vehicle",  lfq_cols, value = TRUE)

  lfq_mat <- pg[, c("Protein.IDs", "Gene.names", lfq_cols)]
  lfq_mat[lfq_mat == 0] <- NA

  # Log2 transform + median normalisation
  for (col in lfq_cols) {
    lfq_mat[[col]] <- log2(lfq_mat[[col]] + 1)
    lfq_mat[[col]] <- lfq_mat[[col]] - median(lfq_mat[[col]], na.rm = TRUE)
  }

  # Fold-change and t-test
  lfq_mat$mean_treated <- rowMeans(lfq_mat[, treatment_cols], na.rm = TRUE)
  lfq_mat$mean_control <- rowMeans(lfq_mat[, control_cols],   na.rm = TRUE)
  lfq_mat$log2FC       <- lfq_mat$mean_treated - lfq_mat$mean_control

  lfq_mat$pval <- apply(lfq_mat, 1, function(row) {
    t_vals <- as.numeric(row[treatment_cols])
    c_vals <- as.numeric(row[control_cols])
    if (sum(!is.na(t_vals)) < 2 || sum(!is.na(c_vals)) < 2) return(NA_real_)
    tryCatch(t.test(t_vals, c_vals)$p.value, error = function(e) NA_real_)
  })

  lfq_mat$padj <- p.adjust(lfq_mat$pval, method = "BH")
  write.table(lfq_mat, file.path(outdir, "lfq_results.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)

  return(lfq_mat)
}

# ── Map hits to omics ──────────────────────────────────────────────────────────
map_hits_to_omics <- function(hits, deg_results, lfq_results, outdir) {
  sig_genes    <- deg_results$gene_id[deg_results$significant %in% TRUE]
  sig_proteins <- if (!is.null(lfq_results$Gene.names)) {
    lfq_results$Gene.names[!is.na(lfq_results$padj) & lfq_results$padj < 0.05]
  } else character(0)

  # For each hit, compute overlap with omics signatures
  overlap_df <- hits %>%
    rowwise() %>%
    mutate(
      n_deg_targets    = length(intersect(
        strsplit(compound_id, "_")[[1]], sig_genes)),
      n_protein_targets = length(intersect(
        strsplit(compound_id, "_")[[1]], sig_proteins)),
      deg_overlap_pct  = ifelse(length(sig_genes) > 0,
        n_deg_targets / length(sig_genes) * 100, 0)
    ) %>%
    ungroup()

  write.table(overlap_df %>% select(-any_of("fit_object")),
    file.path(outdir, "hits_omics_overlap.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE)

  return(overlap_df)
}

# ── Volcano plot ──────────────────────────────────────────────────────────────
plot_volcano <- function(res_df, outdir) {
  top20 <- res_df %>% filter(significant) %>% arrange(padj) %>% head(20)

  p <- ggplot(res_df, aes(log2FoldChange, -log10(padj), colour = direction)) +
    geom_point(alpha = 0.6, size = 1.2) +
    geom_text_repel(data = top20, aes(label = gene_id),
                    size = 2.5, max.overlaps = 15) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey50") +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey50") +
    scale_colour_manual(values = c(up = "#e63946", down = "#457b9d", ns = "grey75")) +
    labs(title = "DESeq2 — Compound-treated vs Vehicle",
         x = expression(log[2]~FC), y = expression(-log[10]~padj),
         colour = NULL) +
    theme_classic(base_size = 12)

  ggsave(file.path(outdir, "volcano.pdf"), p, width = 8, height = 7)
}

# ── Demo generators ───────────────────────────────────────────────────────────
make_demo_deg_results <- function(alpha, lfc_threshold, outdir) {
  set.seed(42)
  n <- 15000
  lfc  <- rnorm(n, 0, 0.8)
  pval <- runif(n)
  lfc[1:300]  <- rnorm(300, 2.5, 0.6)
  pval[1:300] <- runif(300, 1e-8, 0.001)
  lfc[301:600]  <- rnorm(300, -2.2, 0.6)
  pval[301:600] <- runif(300, 1e-8, 0.001)

  res <- data.frame(
    gene_id        = paste0("GENE_", seq_len(n)),
    log2FoldChange = round(lfc, 3),
    pvalue         = pval,
    padj           = p.adjust(pval, "BH"),
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      significant = padj < alpha & abs(log2FoldChange) >= lfc_threshold,
      direction   = case_when(
        significant & log2FoldChange > 0 ~ "up",
        significant & log2FoldChange < 0 ~ "down",
        TRUE ~ "ns"
      )
    )

  write.table(res, file.path(outdir, "deseq2_results.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  plot_volcano(res, outdir)
  return(res)
}

make_demo_lfq_results <- function(outdir) {
  set.seed(99)
  n <- 3000
  res <- data.frame(
    Protein.IDs  = paste0("PROT_", seq_len(n)),
    Gene.names   = paste0("GENE_", seq_len(n)),
    log2FC       = rnorm(n, 0, 0.9),
    pval         = runif(n),
    stringsAsFactors = FALSE
  )
  res$padj <- p.adjust(res$pval, "BH")
  write.table(res, file.path(outdir, "lfq_results.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  return(res)
}
