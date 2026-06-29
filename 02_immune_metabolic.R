# ============================================================================
# Stage 2: 免疫浸润分析与代谢通路活性评分
# ============================================================================
# 使用纯R实现避免R 4.6.0包兼容性问题
# ============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(pheatmap)
  library(corrplot)
  library(parallel)
  library(reshape2)
})

PROJECT <- "H:/data/.openclaw/workspace/sepsis_project"
setwd(PROJECT)

# 加载纯R ssGSEA实现
source("scripts/00_ssgsea_pure.R")

# ---- 2.1 免疫去卷积（基于ssGSEA + 标记基因） ----
run_immune_deconv <- function(exprs_mat, output_dir = NULL) {
  cat("\n[2.1] Running immune infiltration analysis (ssGSEA-based)\n")
  
  # 使用自定义免疫去卷积
  immune_scores <- run_custom_immune_deconv(exprs_mat)
  
  # 保存
  if (!is.null(output_dir)) {
    write.csv(immune_scores, file.path(output_dir, "immune_infiltration_scores.csv"))
    
    # 可视化热图
    n_cells <- nrow(immune_scores)
    # 检查数值差异
    score_range <- range(immune_scores, na.rm = TRUE)
    if (diff(score_range) < 1e-10) {
      cat("  (All scores near zero, skipping immune heatmap)\n")
    } else {
      pdf(file.path(output_dir, "immune_heatmap.pdf"), width = 10, height = max(6, n_cells * 0.4))
      pheatmap(immune_scores,
               scale = "row",
               clustering_method = "ward.D2",
               show_colnames = FALSE,
               main = "Immune Cell Infiltration (ssGSEA)",
               color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
               fontsize_row = 8)
      dev.off()
    }
    
    # 箱线图汇总
    score_var <- apply(immune_scores, 1, var, na.rm = TRUE)
    if (sum(score_var > 0, na.rm = TRUE) > 0) {
      immune_df <- as.data.frame(t(immune_scores))
      immune_df$Sample <- rownames(immune_df)
      immune_long <- reshape2::melt(immune_df, id.vars = "Sample",
                                     variable.name = "CellType", value.name = "Score")
      
      p <- ggplot(immune_long, aes(x = CellType, y = Score, fill = CellType)) +
        geom_boxplot(alpha = 0.7, outlier.size = 0.5) +
        theme_minimal() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
              legend.position = "none") +
        labs(title = "Immune Cell Infiltration Scores", x = "", y = "ssGSEA Score")
      ggsave(file.path(output_dir, "immune_boxplot.pdf"), p, width = 12, height = 5)
    }  # close if (score_var > 0)
  }  # close if (!is.null(output_dir))
  
  return(immune_scores)
}

# ---- 2.2 代谢通路活性评分（纯R ssGSEA） ----
run_metabolic_gsva <- function(exprs_mat, output_dir = NULL) {
  cat("\n[2.2] Running metabolic pathway activity scoring\n")
  
  # 获取代谢通路基因集
  gene_sets <- get_metabolic_gene_sets()
  cat(sprintf("  Loaded %d metabolic gene sets\n", length(gene_sets)))
  
  # 运行纯R ssGSEA
  mat <- as.matrix(exprs_mat)
  cat("  Running ssGSEA (this may take a few minutes)...\n")
  
  gsva_results <- run_ssgsea_pure(mat, gene_sets)
  
  cat(sprintf("  ssGSEA complete: %d pathways x %d samples\n", nrow(gsva_results), ncol(gsva_results)))
  
  # 保存
  if (!is.null(output_dir)) {
    write.csv(gsva_results, file.path(output_dir, "metabolic_pathways_scores.csv"))
    
    # Top 30通路热图
    n_show <- min(30, nrow(gsva_results))
    pdf(file.path(output_dir, "metabolic_pathways_heatmap.pdf"), 
        width = 12, height = 10)
    pheatmap(gsva_results[1:n_show, ],
             scale = "row",
             clustering_method = "ward.D2",
             show_colnames = FALSE,
             main = "Metabolic Pathway Activity (ssGSEA)",
             fontsize_row = 7)
    dev.off()
  }
  
  return(gsva_results)
}

# ---- 2.3 免疫-代谢相关性分析 ----
immune_metabolic_corr <- function(immune_scores, metabolic_scores, 
                                    output_dir = NULL, p_threshold = 0.05) {
  cat("\n[2.3] Immune-metabolic correlation analysis\n")
  
  # 共同样本
  common <- intersect(colnames(immune_scores), colnames(metabolic_scores))
  cat(sprintf("  Common samples: %d\n", length(common)))
  
  if (length(common) < 10) {
    cat("  Warning: too few common samples\n")
    return(NULL)
  }
  
  imm <- immune_scores[, common, drop = FALSE]
  met <- metabolic_scores[, common, drop = FALSE]
  
  # Spearman相关
  cor_mat <- cor(t(imm), t(met), method = "spearman")
  pval_mat <- matrix(1, nrow = nrow(cor_mat), ncol = ncol(cor_mat))
  
  for (i in 1:nrow(cor_mat)) {
    for (j in 1:ncol(cor_mat)) {
      test <- suppressWarnings(cor.test(as.numeric(imm[i, ]), as.numeric(met[j, ]), 
                                        method = "spearman"))
      pval_mat[i, j] <- test$p.value
    }
  }
  
  rownames(cor_mat) <- rownames(imm)
  colnames(cor_mat) <- rownames(met)
  rownames(pval_mat) <- rownames(imm)
  colnames(pval_mat) <- rownames(met)
  
  # 显著性标记
  sig_pairs <- sum(pval_mat < p_threshold, na.rm = TRUE)
  cat(sprintf("  Significant pairs (p<%.3f): %d\n", p_threshold, sig_pairs))
  
  if (!is.null(output_dir)) {
    write.csv(cor_mat, file.path(output_dir, "immune_metabolic_correlation.csv"))
    write.csv(pval_mat, file.path(output_dir, "immune_metabolic_pvalues.csv"))
    
    # 相关性热图
    n_show <- min(15, nrow(cor_mat))
    pdf(file.path(output_dir, "immune_metabolic_corrplot.pdf"), 
        width = 14, height = 8)
    corrplot(cor_mat[1:n_show, 1:min(20, ncol(cor_mat))],
             method = "color",
             type = "full",
             tl.col = "black", tl.cex = 0.6,
             col = colorRampPalette(c("blue", "white", "red"))(100),
             title = "Immune-Metabolic Correlation",
             mar = c(2, 2, 2, 2))
    dev.off()
    
    # 提取交叉基因
    # 找出与免疫高度相关的代谢通路中的基因
    high_cor <- which(abs(cor_mat) > 0.5 & pval_mat < p_threshold, arr.ind = TRUE)
    if (nrow(high_cor) > 0) {
      write.csv(data.frame(
        ImmuneCell = rownames(cor_mat)[high_cor[, 1]],
        MetabolicPathway = colnames(cor_mat)[high_cor[, 2]],
        Correlation = cor_mat[high_cor],
        Pvalue = pval_mat[high_cor]
      ), file.path(output_dir, "high_correlation_pairs.csv"), row.names = FALSE)
    }
  }
  
  return(list(correlation = cor_mat, pvalue = pval_mat))
}

cat("\n[2] Stage 2 loaded: Immune + Metabolic analysis ready\n")
