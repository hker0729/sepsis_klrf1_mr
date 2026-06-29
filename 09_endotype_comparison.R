setwd("F:/data/.openclaw/workspace/sepsis_project")

# ============================================================================
# 09_endotype_comparison.R — Sepsis Endotype Comparison (Mars1-4 vs S1/S2/S3)
# ============================================================================

cat("=============================================================\n")
cat("Step 2: Sepsis Endotype Comparison (Mars1-4 vs S1/S2/S3)\n")
cat("=============================================================\n")

suppressPackageStartupMessages({
  library(ggplot2)
  library(pheatmap)
  library(dplyr)
  library(tidyr)
  library(RColorBrewer)
  library(gridExtra)
})

dir.create("output/09_endotype", showWarnings=FALSE, recursive=TRUE)
dir.create("manuscript/figures", showWarnings=FALSE, recursive=TRUE)

# ---- 1. Load data ----
cat("\n--- Loading data ---\n")

full <- readRDS("data/geo/GSE65682_processed_full.rds")
exprs <- full$exprs
pdata <- full$pdata

cat("GSE65682 full:", nrow(exprs), "genes,", ncol(exprs), "samples\n")
print(table(pdata$endotype_class, useNA = "ifany"))

genes_df <- read.csv("output/stage3/ml_consensus_genes.csv", stringsAsFactors=FALSE)
consensus_genes <- genes_df$Gene
clean_genes <- consensus_genes[consensus_genes %in% rownames(exprs)]
cat("Consensus genes present in GSE65682:", paste(clean_genes, collapse=", "), "\n")

sepsis_idx <- which(pdata$endotype_class != "NA" & pdata$endotype_class != "")
exprs_sub <- exprs[clean_genes, sepsis_idx, drop=FALSE]
pdata_sub <- pdata[sepsis_idx, , drop=FALSE]
cat("Samples with Mars endotypes:", nrow(pdata_sub), "\n")

# ---- 2. Load our subtyping data ----
cat("\n--- Loading subtyping data ---\n")
train_exprs <- readRDS("data/processed/training_exprs.rds")
train_clin <- readRDS("data/processed/training_clinical.rds")
cluster_assign <- readRDS("output/06_subtyping/cluster_assignments.rds")

# Strip quotes from all IDs
names(cluster_assign) <- gsub('"', '', names(cluster_assign))
train_clin$sample_id <- gsub('"', '', train_clin$sample_id)
colnames(train_exprs) <- gsub('"', '', colnames(train_exprs))

# Merge clusters
train_clin$cluster <- NA
match_idx <- match(train_clin$sample_id, names(cluster_assign))
train_clin$cluster <- cluster_assign[match_idx]
train_clin$cluster <- paste0("S", train_clin$cluster)
cat("Cluster distribution:\n")
print(table(train_clin$cluster, useNA = "ifany"))

# Subset training expression
train_genes <- intersect(consensus_genes, rownames(train_exprs))
cat("Genes in training:", paste(train_genes, collapse=", "), "\n")
train_expr_sub <- train_exprs[train_genes, , drop=FALSE]
rownames(train_expr_sub) <- gsub("_at", "", rownames(train_expr_sub))

# ---- 3. Mars endotype heatmap ----
cat("\n--- Generating Mars endotype heatmap ---\n")
mars_genes <- intersect(clean_genes, rownames(exprs))
mars_expr <- exprs[mars_genes, sepsis_idx, drop=FALSE]
rownames(mars_expr) <- gsub("_at", "", rownames(mars_expr))

mars_anno <- data.frame(
  row.names = make.unique(as.character(pdata_sub$sample_id)),
  Mars_Endotype = pdata_sub$endotype_class,
  stringsAsFactors = FALSE
)

mars_colors <- list(
  Mars_Endotype = c(Mars1 = "#E41A1C", Mars2 = "#377EB8", 
                    Mars3 = "#4DAF4A", Mars4 = "#984EA3")
)

if (ncol(mars_expr) > 3) {
  mars_expr_scaled <- t(scale(t(mars_expr)))
  valid_rows <- apply(mars_expr_scaled, 1, function(x) all(is.finite(x)) && sd(x, na.rm=TRUE) > 0)
  mars_expr_scaled <- mars_expr_scaled[valid_rows, , drop=FALSE]
  
  max_show <- min(ncol(mars_expr_scaled), 200)
  mars_expr_show <- mars_expr_scaled[, 1:max_show, drop=FALSE]
  mars_anno_show <- mars_anno[1:max_show, , drop=FALSE]
  
  png("manuscript/figures/fig11a_mars_endotype_heatmap.png", 
      width = 12, height = 8, units = "in", res = 300)
  pheatmap(mars_expr_show,
           annotation_col = mars_anno_show,
           annotation_colors = mars_colors,
           scale = "none",
           show_colnames = FALSE,
           cluster_rows = TRUE,
           cluster_cols = TRUE,
           main = "Consensus Gene Expression by Mars Endotype",
           color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
           fontsize_row = 10)
  dev.off()
  cat("Saved: manuscript/figures/fig11a_mars_endotype_heatmap.png\n")
}

# ---- 4. Our subtype heatmap ----
cat("\n--- Generating our subtype heatmap ---\n")
train_clin_sub <- train_clin[!is.na(train_clin$cluster), ]
cat("train_clin_sub rows:", nrow(train_clin_sub), "\n")

# Match samples between expression and clinical
train_samples <- intersect(colnames(train_expr_sub), train_clin_sub$sample_id)
cat("Matching samples for heatmap:", length(train_samples), "\n")

if (length(train_samples) > 2) {
  train_clin_sub <- train_clin_sub[match(train_samples, train_clin_sub$sample_id), , drop=FALSE]
  train_expr_show <- train_expr_sub[, train_samples, drop=FALSE]
  
  train_anno <- data.frame(
    row.names = train_samples,
    Our_Subtype = train_clin_sub$cluster,
    stringsAsFactors = FALSE
  )
  
  our_colors <- list(
    Our_Subtype = c(S1 = "#E41A1C", S2 = "#377EB8", S3 = "#4DAF4A")
  )
  
  train_expr_scaled <- t(scale(t(train_expr_show)))
  valid_rows <- apply(train_expr_scaled, 1, function(x) all(is.finite(x)) && sd(x, na.rm=TRUE) > 0)
  train_expr_scaled <- train_expr_scaled[valid_rows, , drop=FALSE]
  
  if (nrow(train_expr_scaled) >= 2 && ncol(train_expr_scaled) >= 2) {
    png("manuscript/figures/fig11b_our_subtype_heatmap.png", 
        width = 12, height = 8, units = "in", res = 300)
    pheatmap(train_expr_scaled,
             annotation_col = train_anno,
             annotation_colors = our_colors,
             scale = "none",
             show_colnames = FALSE,
             cluster_rows = TRUE,
             cluster_cols = TRUE,
             main = "Consensus Gene Expression by Our Immunometabolic Subtype",
             color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
             fontsize_row = 10)
    dev.off()
    cat("Saved: manuscript/figures/fig11b_our_subtype_heatmap.png\n")
  }
}

# ---- 5. Mars signature score comparison ----
cat("\n--- Mars signature score comparison ---\n")

mars_signatures <- list(
  Mars1 = c("MMP8", "OLFM4", "RETN", "LTF", "CEACAM8", "ARG1", "ELANE"),
  Mars2 = c("HLA-DRA", "HLA-DRB4", "HLA-DQA1", "HLA-DQB1", "CD74"),
  Mars3 = c("NLRP1", "CASP5", "IL18", "IL1R2"),
  Mars4 = c("GNLY", "NKG7", "PRF1", "GZMA", "GZMB", "GZMH", "KLRD1")
)

compute_signature_score <- function(expr, genes) {
  genes_present <- intersect(genes, rownames(expr))
  if (length(genes_present) < 2) return(rep(NA, ncol(expr)))
  colMeans(expr[genes_present, , drop=FALSE])
}

signature_df <- data.frame(
  sample = train_samples,
  Our_Subtype = train_clin_sub$cluster[match(train_samples, train_clin_sub$sample_id)],
  stringsAsFactors = FALSE
)

for (sig_name in names(mars_signatures)) {
  scores <- compute_signature_score(train_expr_show, mars_signatures[[sig_name]])
  signature_df[[sig_name]] <- scores
}

sig_long <- pivot_longer(signature_df, 
                         cols = all_of(names(mars_signatures)),
                         names_to = "Signature", values_to = "Score")
sig_long <- sig_long[!is.na(sig_long$Score), ]

if (nrow(sig_long) > 0) {
  p <- ggplot(sig_long, aes(x = Our_Subtype, y = Score, fill = Our_Subtype)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7) +
    geom_jitter(width = 0.2, alpha = 0.5, size = 1.5) +
    facet_wrap(~ Signature, scales = "free_y", ncol = 2) +
    scale_fill_manual(values = c(S1 = "#E41A1C", S2 = "#377EB8", S3 = "#4DAF4A")) +
    labs(title = "Mars Endotype Signature Scores by Our Subtypes",
         x = "Our Subtype", y = "Signature Score") +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, size = 14),
          strip.background = element_rect(fill = "grey90"),
          strip.text = element_text(face = "bold"))
  
  ggsave("manuscript/figures/fig11c_mars_signature_comparison.png", p, 
         width = 12, height = 10, dpi = 300)
  cat("Saved: manuscript/figures/fig11c_mars_signature_comparison.png\n")
  
  # Statistical tests
  cat("\n--- Statistical comparison ---\n")
  for (sig_name in names(mars_signatures)) {
    df_temp <- na.omit(data.frame(Score = signature_df[[sig_name]], 
                                  Subtype = signature_df$Our_Subtype))
    if (length(unique(df_temp$Subtype)) >= 2 && nrow(df_temp) > 0) {
      kw <- kruskal.test(Score ~ Subtype, data = df_temp)
      cat(sprintf("  %s: Kruskal-Wallis chi-sq = %.2f, p = %.4e\n", 
                  sig_name, kw$statistic, kw$p.value))
    }
  }
}

# ---- 6. Save results ----
cat("\n--- Saving results ---\n")
write.csv(signature_df, "output/09_endotype/mars_signature_scores.csv", row.names = FALSE)

mars_summary <- data.frame(Gene = mars_genes, stringsAsFactors = FALSE)
for (mars_class in c("Mars1", "Mars2", "Mars3", "Mars4")) {
  idx <- which(pdata_sub$endotype_class == mars_class)
  if (length(idx) > 0) {
    mars_summary[[paste0(mars_class, "_mean")]] <- rowMeans(mars_expr[, idx, drop=FALSE])
  }
}
write.csv(mars_summary, "output/09_endotype/mars_gene_expression.csv", row.names = FALSE)

cat("\n=============================================================\n")
cat("Step 2 Complete!\n")
cat("=============================================================\n")
