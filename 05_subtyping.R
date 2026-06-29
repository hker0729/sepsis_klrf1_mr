# ============================================================================
# Stage 5: 免疫代谢分子分型
# ============================================================================
# 1. ConsensusClusterPlus 共识聚类
# 2. 亚型特征比较（免疫、代谢、临床）
# 3. 列线图构建
# ============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
})

# survminer和ggpubr用于KM曲线，按需加载
if (requireNamespace("survival", quietly = TRUE)) library(survival)
HAS_SURVMINER <- requireNamespace("survminer", quietly = TRUE) && 
                 requireNamespace("ggpubr", quietly = TRUE)
if (HAS_SURVMINER) library(survminer)

PROJECT <- "H:/data/.openclaw/workspace/sepsis_project"
setwd(PROJECT)

# ---- 5.1 共识聚类 ----
run_consensus_clustering <- function(exprs_mat, key_genes, max_k = 6,
                                      output_dir = NULL, reps = 1000) {
  cat("\n[5.1] Running consensus clustering\n")
  
  # 提取关键基因表达
  genes <- intersect(key_genes, rownames(exprs_mat))
  cat(sprintf("  Using %d key genes for clustering\n", length(genes)))
  
  if (length(genes) < 2) {
    stop("Need at least 2 genes for clustering")
  }
  
  data_for_clust <- as.matrix(exprs_mat[genes, ])
  
  # 运行ConsensusClusterPlus
  set.seed(42)
  cc_result <- ConsensusClusterPlus(
    data_for_clust,
    maxK = max_k,
    reps = reps,
    pItem = 0.8,
    pFeature = 1,
    clusterAlg = "hc",
    distance = "spearman",
    seed = 42,
    plot = "pdf",
    title = file.path(output_dir, "consensus_clustering") 
  )
  
  # 选择最优K值
  # 看CDF曲线和Delta area
  delta_area <- cc_result[[length(cc_result)]]$deltaArea
  optimal_k <- NULL
  
  for (k in 2:max_k) {
    # 比较K和K-1的consensus distribution
    cat(sprintf("  K=%d: delta area=%.4f\n", k, cc_result[[k]]$deltaArea))
  }
  
  # 默认选择最优K（结合delta area和临床意义）
  # PAC法选择（Proportion of Ambiguous Clustering）
  pac_values <- sapply(2:max_k, function(k) {
    cm <- cc_result[[k]]$consensusMatrix
    low <- sum(cm[upper.tri(cm)] <= 0.3) / sum(upper.tri(cm))
    high <- sum(cm[upper.tri(cm)] >= 0.7) / sum(upper.tri(cm))
    return(1 - (high - low))
  })
  
  optimal_k <- which.min(pac_values) + 1  # +1因为从K=2开始
  cat(sprintf("  Optimal K (by PAC): %d\n", optimal_k))
  
  # 提取聚类结果
  cluster_assignment <- cc_result[[optimal_k]]$consensusClass
  cat(sprintf("  Cluster sizes: %s\n", 
              paste(table(cluster_assignment), collapse = ", ")))
  
  # 保存
  if (!is.null(output_dir)) {
    write.csv(data.frame(Sample = names(cluster_assignment),
                          Cluster = cluster_assignment),
              file.path(output_dir, "cluster_assignment.csv"),
              row.names = FALSE)
  }
  
  return(list(
    cc = cc_result,
    assignment = cluster_assignment,
    optimal_k = optimal_k,
    pac = pac_values
  ))
}

# ---- 5.2 亚型特征比较 ----
compare_subtypes <- function(cluster_assignment, immune_mat, metabolic_scores,
                              clinical_data = NULL, survival_data = NULL,
                              output_dir = NULL) {
  cat("\n[5.2] Comparing subtype characteristics\n")
  
  # 确保样本一致
  common_samples <- intersect(names(cluster_assignment), 
                              colnames(immune_mat))
  cluster <- cluster_assignment[common_samples]
  
  # 确保样本一致
  common_samples <- intersect(names(cluster_assignment), 
                              colnames(immune_mat))
  cluster <- cluster_assignment[common_samples]
  
  # 免疫浸润比较
  cat("  Comparing immune infiltration across subtypes...\n")
  immune_sub <- immune_mat[, common_samples, drop = FALSE]
  
  # 代谢通路比较
  cat("  Comparing metabolic pathways across subtypes...\n")
  metab_sub <- metabolic_scores[, common_samples, drop = FALSE]
  
  # 差异检验 (Kruskal-Wallis)
  immune_pvals <- apply(immune_sub, 1, function(x) {
    kruskal.test(x ~ cluster)$p.value
  })
  
  metab_pvals <- apply(metab_sub, 1, function(x) {
    kruskal.test(x ~ cluster)$p.value
  })
  
  cat(sprintf("  Immune cell types with significant difference: %d/%d\n",
              sum(immune_pvals < 0.05), length(immune_pvals)))
  cat(sprintf("  Metabolic pathways with significant difference: %d/%d\n",
              sum(metab_pvals < 0.05), length(metab_pvals)))
  
  # 保存
  if (!is.null(output_dir)) {
    # 免疫热图
    pdf(file.path(output_dir, "immune_by_subtype.pdf"), 
        width = 10, height = 8)
    annotation_col <- data.frame(Subtype = as.factor(cluster), 
                                  row.names = common_samples)
    pheatmap(immune_sub,
             scale = "row",
             annotation_col = annotation_col,
             clustering_method = "ward.D2",
             show_colnames = FALSE,
             main = "Immune Infiltration by Subtype",
             color = colorRampPalette(c("navy", "white", "firebrick3"))(100))
    dev.off()
    
    # 生存分析
    if (!is.null(survival_data) && requireNamespace("survival", quietly = TRUE)) {
      cat("  Survival analysis across subtypes...\n")
      
      library(survival)
      surv_df <- survival_data
      if (is.data.frame(surv_df) && all(c("time", "status") %in% colnames(surv_df))) {
        rownames(surv_df) <- common_samples
        surv_df$Subtype <- as.factor(cluster)
        
        # KM曲线
        fit <- survfit(Surv(time, status) ~ Subtype, data = surv_df)
        
        if (HAS_SURVMINER) {
          p <- ggsurvplot(fit, data = surv_df,
                           pval = TRUE,
                           risk.table = TRUE,
                           palette = "jco",
                           title = "Survival by Immunometabolic Subtype",
                           xlab = "Time (days)")
          pdf(file.path(output_dir, "survival_by_subtype.pdf"), 
              width = 8, height = 6)
          print(p)
          dev.off()
        } else {
          # 基础生存曲线
          pdf(file.path(output_dir, "survival_by_subtype.pdf"), 
              width = 8, height = 6)
          plot(fit, col = 1:length(unique(cluster)), 
               lwd = 2, xlab = "Time", ylab = "Survival Probability",
               main = "Survival by Subtype")
          legend("topright", legend = paste("Subtype", sort(unique(cluster))),
                 col = 1:length(unique(cluster)), lwd = 2)
          dev.off()
        }
      }
    }
  }
  
  # 命名亚型
  # 根据免疫和代谢特征命名
  cat("  Subtype characterization:\n")
  for (s in sort(unique(cluster))) {
    immune_mean <- rowMeans(immune_sub[, cluster == s, drop = FALSE])
    metab_mean <- rowMeans(metab_sub[, cluster == s, drop = FALSE])
    
    top_immune <- names(sort(immune_mean, decreasing = TRUE))[1:3]
    top_metab <- names(sort(metab_mean, decreasing = TRUE))[1:3]
    
    cat(sprintf("    Subtype %d: High %s | Active %s\n", 
                s,
                paste(top_immune, collapse = ", "),
                paste(top_metab, collapse = ", ")))
  }
  
  return(list(
    immune_pvals = immune_pvals,
    metab_pvals = metab_pvals,
    cluster = cluster
  ))
}

# ---- 5.3 列线图 ----
build_nomogram <- function(risk_score, key_genes_expr, clinical_data,
                            survival_data, output_dir = NULL) {
  cat("\n[5.3] Building nomogram\n")
  
  if (!requireNamespace("rms", quietly = TRUE)) {
    cat("  rms package not available. Skipping nomogram.\n")
    return(NULL)
  }
  
  library(rms)
  
  # 准备数据
  df <- data.frame(
    RiskScore = risk_score,
    SurvTime = survival_data$time,
    SurvStatus = survival_data$status,
    stringsAsFactors = FALSE
  )
  
  # 添加临床变量
  if (!is.null(clinical_data)) {
    for (col in colnames(clinical_data)) {
      if (is.numeric(clinical_data[[col]])) {
        df[[col]] <- clinical_data[[col]]
      } else {
        df[[col]] <- as.factor(clinical_data[[col]])
      }
    }
  }
  
  # Cox回归
  dd <- datadist(df)
  options(datadist = "dd")
  
  cox_model <- cph(Surv(SurvTime, SurvStatus) ~ RiskScore, 
                    data = df, x = TRUE, y = TRUE, surv = TRUE)
  
  # 列线图
  if (!is.null(output_dir)) {
    pdf(file.path(output_dir, "nomogram.pdf"), width = 10, height = 7)
    nom <- nomogram(cox_model, 
                     fun = function(x) plogis(x),
                     lp = TRUE,
                     funlabel = "Probability")
    plot(nom, xfrac = 0.3)
    dev.off()
    
    # C-index
    c_index <- rcorrcens(Surv(SurvTime, SurvStatus) ~ predict(cox_model), data = df)
    cat(sprintf("  C-index: %.3f\n", 1 - c_index[1]))
  }
  
  return(list(model = cox_model, c_index = c_index))
}

cat("\n[5] Stage 5 functions loaded. Subtyping ready.\n")
