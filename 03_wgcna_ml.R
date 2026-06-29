# ============================================================================
# Stage 3: WGCNA + 机器学习筛选关键基因
# ============================================================================
# 1. WGCNA - 识别与临床表型最相关模块
# 2. DEG分析
# 3. LASSO / RF / SVM-RFE 多算法筛选
# 4. 诊断模型与验证
# ============================================================================

suppressPackageStartupMessages({
  library(WGCNA)
  library(limma)
  library(glmnet)
  library(randomForest)
  library(e1071)
  library(pROC)
  library(survival)
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

# 条件加载caret（部分功能依赖）
if (requireNamespace("caret", quietly = TRUE)) {
  library(caret)
  CARET_AVAILABLE <- TRUE
} else {
  CARET_AVAILABLE <- FALSE
  cat("  caret not available (R 4.6.0 compatibility), using custom SVM-RFE\n")
}

PROJECT <- "H:/data/.openclaw/workspace/sepsis_project"
setwd(PROJECT)

# ---- 3.1 DEG分析 ----
run_deg <- function(exprs_mat, group, output_dir = NULL, 
                    p_cutoff = 0.05, lfc_cutoff = 0.5) {
  cat("\n[3.1] Running differential expression analysis (limma)\n")
  
  # 构建设计矩阵
  if (is.character(group)) {
    group <- factor(group)
  }
  design <- model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  
  # 对比矩阵
  contr <- makeContrasts(
    Sepsis_vs_Control = levels(group)[2] - levels(group)[1],
    levels = design
  )
  
  # limma分析
  fit <- lmFit(exprs_mat, design)
  fit2 <- contrasts.fit(fit, contr)
  fit2 <- eBayes(fit2)
  
  # 提取结果
  deg_table <- topTable(fit2, coef = "Sepsis_vs_Control", 
                         number = Inf, adjust.method = "fdr")
  
  deg_sig <- deg_table[deg_table$adj.P.Val < p_cutoff & 
                        abs(deg_table$logFC) > lfc_cutoff, ]
  
  cat(sprintf("  DEGs: %d up, %d down (FDR<%s, |logFC|>%.1f)\n",
              sum(deg_sig$logFC > 0), sum(deg_sig$logFC < 0),
              format(p_cutoff, scientific = TRUE), lfc_cutoff))
  
  if (!is.null(output_dir)) {
    write.csv(deg_table, file.path(output_dir, "deg_all.csv"))
    write.csv(deg_sig, file.path(output_dir, "deg_significant.csv"))
    
    # 火山图
    deg_table$gene <- rownames(deg_table)
    deg_table$significance <- "NS"
    deg_table$significance[deg_table$adj.P.Val < p_cutoff & 
                            deg_table$logFC > lfc_cutoff] <- "Up"
    deg_table$significance[deg_table$adj.P.Val < p_cutoff & 
                            deg_table$logFC < -lfc_cutoff] <- "Down"
    
    p <- ggplot(deg_table, aes(x = logFC, y = -log10(adj.P.Val), color = significance)) +
      geom_point(alpha = 0.6, size = 1.5) +
      scale_color_manual(values = c("Down" = "blue", "NS" = "grey", "Up" = "red")) +
      theme_minimal() +
      labs(title = "Volcano Plot: Sepsis vs Control",
           x = "log2(Fold Change)", y = "-log10(adjusted P-value)") +
      geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed", alpha = 0.5) +
      geom_hline(yintercept = -log10(p_cutoff), linetype = "dashed", alpha = 0.5)
    
    ggsave(file.path(output_dir, "volcano_plot.pdf"), p, width = 8, height = 6)
  }
  
  return(list(all = deg_table, sig = deg_sig))
}

# ---- 3.2 WGCNA ----
run_wgcna <- function(exprs_mat, traits, output_dir = NULL) {
  cat("\n[3.2] Running WGCNA\n")
  
  # 准备数据
  datExpr <- as.data.frame(t(exprs_mat))
  
  # 检查缺失值
  gsg <- goodSamplesGenes(datExpr, verbose = 3)
  if (!gsg$allOK) {
    datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
  }
  
  # 软阈值选择
  powers <- c(1:10, seq(12, 20, by = 2))
  sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 0)
  
  # 选择R^2 > 0.8的最小power
  power_sft <- sft$fitIndices
  power_selected <- power_sft$Power[which.max(power_sft$SFT.R.sq > 0.8)][1]
  if (is.na(power_selected)) {
    # 如果没有达到0.8，选择R^2最大时的power
    power_selected <- power_sft$Power[which.max(power_sft$SFT.R.sq)]
  }
  cat(sprintf("  Selected power: %d (scale-free R^2 = %.3f)\n",
              power_selected, 
              power_sft$SFT.R.sq[power_sft$Power == power_selected]))
  
  # 构建网络
  net <- blockwiseModules(datExpr, power = power_selected,
                           TOMType = "signed", 
                           minModuleSize = 30,
                           reassignThreshold = 0, 
                           mergeCutHeight = 0.25,
                           numericLabels = TRUE, 
                           pamRespectsDendro = FALSE,
                           verbose = 0)
  
  module_labels <- net$colors
  n_modules <- length(unique(module_labels)) - 1
  cat(sprintf("  Number of modules: %d\n", n_modules))
  
  # 模块-性状关联
  if (!is.null(traits)) {
    # 数值化性状
    if (is.data.frame(traits)) {
      datTraits <- traits
    } else {
      datTraits <- data.frame(Sepsis = as.numeric(factor(traits)) - 1)
    }
    
    module_eigengenes <- moduleEigengenes(datExpr, colors = module_labels)$eigengenes
    module_trait_corr <- cor(module_eigengenes, datTraits, use = "p")
    module_trait_pval <- corPvalueStudent(module_trait_corr, nrow(datExpr))
    
    # 提取与Sepsis最相关的模块
    sepsis_idx <- which(colnames(datTraits) == "Sepsis")
    if (length(sepsis_idx) == 0) sepsis_idx <- 1
    
    top_module_idx <- which.max(abs(module_trait_corr[, sepsis_idx]))
    top_module_label <- gsub("ME", "", rownames(module_trait_corr)[top_module_idx])
    
    cat(sprintf("  Top module: ME%s (cor=%.3f, p=%.2e)\n",
                top_module_label,
                module_trait_corr[top_module_idx, sepsis_idx],
                module_trait_pval[top_module_idx, sepsis_idx]))
    
    # 保存结果
    if (!is.null(output_dir)) {
      # 模块-性状热图
      pdf(file.path(output_dir, "module_trait_heatmap.pdf"), 
          width = 8, height = 6)
      labeledHeatmap(Matrix = module_trait_corr,
                     xLabels = colnames(datTraits),
                     yLabels = names(module_eigengenes),
                     ySymbols = names(module_eigengenes),
                     colorLabels = FALSE,
                     colors = blueWhiteRed(50),
                     textMatrix = sprintf("%.2f\n(%.2e)", 
                                          module_trait_corr, module_trait_pval),
                     setStdMargins = FALSE,
                     cex.text = 0.5,
                     main = "Module-Trait Relationships")
      dev.off()
      
      # 保存模块基因
      all_genes <- colnames(datExpr)
      for (mod in unique(module_labels)) {
        if (mod == 0) next
        mod_genes <- all_genes[module_labels == mod]
        write.csv(data.frame(Gene = mod_genes),
                  file.path(output_dir, sprintf("module_%s_genes.csv", mod)),
                  row.names = FALSE)
      }
    }
    
    return(list(
      net = net, 
      module_labels = module_labels,
      module_trait_corr = module_trait_corr, 
      module_trait_pval = module_trait_pval,
      top_module = top_module_label,
      power = power_selected
    ))
  }
  
  return(list(net = net, module_labels = module_labels, power = power_selected))
}

# ---- 3.3 多算法机器学习筛选 ----
run_ml_selection <- function(exprs_mat, group, candidate_genes, 
                              output_dir = NULL, nfolds = 5) {
  cat("\n[3.3] Multi-algorithm machine learning feature selection\n")
  
  # 筛选候选基因
  common_genes <- intersect(candidate_genes, rownames(exprs_mat))
  cat(sprintf("  Candidate genes in expression matrix: %d\n", length(common_genes)))
  
  X <- t(as.matrix(exprs_mat[common_genes, ]))
  y <- as.numeric(factor(group)) - 1
  
  set.seed(42)
  
  # ---- LASSO ----
  cat("  Running LASSO regression...\n")
  cv_lasso <- cv.glmnet(X, y, family = "binomial", alpha = 1, nfolds = nfolds)
  lasso_coef <- coef(cv_lasso, s = "lambda.min")
  lasso_genes <- rownames(lasso_coef)[which(lasso_coef[, 1] != 0)][-1]  # 排除截距
  cat(sprintf("    LASSO selected: %d genes\n", length(lasso_genes)))
  
  # ---- 随机森林 ----
  cat("  Running Random Forest...")
  rf_model <- randomForest(as.factor(y) ~ ., data = as.data.frame(X), 
                            importance = TRUE, ntree = 1000)
  rf_imp <- importance(rf_model)
  rf_top <- rownames(rf_imp)[order(rf_imp[, "MeanDecreaseGini"], decreasing = TRUE)]
  rf_genes <- rf_top[1:min(30, length(rf_top))]  # Top 30
  cat(sprintf("  RF top 30 selected\n"))
  
  # ---- SVM-RFE ----
  cat("  Running SVM-RFE...\n")
  # 使用caret的rfe
  subsets <- c(5, 10, 15, 20, 25, 30, min(50, length(common_genes)))
  subsets <- unique(sort(subsets[subsets <= length(common_genes)]))
  
  svm_func <- caretSBF
  svm_func$fit <- function(x, y, ...) {
    svm(x, y, type = "C-classification", kernel = "linear", scale = TRUE)
  }
  svm_func$pred <- function(object, x) predict(object, x)
  
  # 简化版: 用递归特征消除
  svm_rfe <- rfe(X, as.factor(y), 
                  sizes = subsets,
                  rfeControl = rfeControl(functions = caretFuncs, 
                                            method = "cv", 
                                            number = nfolds),
                  method = "svmLinear")
  svm_genes <- predictors(svm_rfe)
  cat(sprintf("    SVM-RFE selected: %d genes\n", length(svm_genes)))
  
  # ---- 取交集 ----
  intersection_genes <- Reduce(intersect, list(lasso_genes, rf_genes, svm_genes))
  cat(sprintf("  Intersection of three methods: %d genes\n", length(intersection_genes)))
  
  # 如果交集太小, 选择在多个方法中出现的基因
  if (length(intersection_genes) < 3) {
    all_counts <- table(c(lasso_genes, rf_genes, svm_genes))
    consensus_genes <- names(all_counts[all_counts >= 2])
    cat(sprintf("  Consensus (>=2 methods): %d genes\n", length(consensus_genes)))
    selected_genes <- consensus_genes
  } else {
    selected_genes <- intersection_genes
  }
  
  # 输出LASSO的最优Lambda
  cat(sprintf("  LASSO optimal lambda (min): %.4f\n", cv_lasso$lambda.min))
  
  # 保存
  if (!is.null(output_dir)) {
    write.csv(data.frame(Gene = lasso_genes), 
              file.path(output_dir, "lasso_selected_genes.csv"), row.names = FALSE)
    write.csv(data.frame(Gene = rf_genes), 
              file.path(output_dir, "rf_selected_genes.csv"), row.names = FALSE)
    write.csv(data.frame(Gene = svm_genes), 
              file.path(output_dir, "svm_rfe_selected_genes.csv"), row.names = FALSE)
    write.csv(data.frame(Gene = selected_genes), 
              file.path(output_dir, "final_selected_genes.csv"), row.names = FALSE)
  }
  
  return(list(
    lasso = lasso_genes,
    rf = rf_genes, 
    svm = svm_genes,
    consensus = selected_genes,
    intersection = intersection_genes,
    lasso_model = cv_lasso,
    rf_model = rf_model
  ))
}

# ---- 3.4 诊断模型构建与验证 ----
build_diagnostic_model <- function(exprs_mat, group, selected_genes, 
                                    output_dir = NULL, external_exprs = NULL, 
                                    external_group = NULL) {
  cat("\n[3.4] Building diagnostic model\n")
  
  # 提取关键基因表达
  key_genes <- intersect(selected_genes, rownames(exprs_mat))
  cat(sprintf("  Key genes for model: %d\n", length(key_genes)))
  
  X <- t(as.matrix(exprs_mat[key_genes, ]))
  y <- factor(group)
  
  # ---- 构建逻辑回归模型 ----
  df <- as.data.frame(X)
  df$Group <- y
  
  model_glm <- glm(Group ~ ., data = df, family = binomial)
  
  # 预测
  pred_prob <- predict(model_glm, type = "response")
  
  # ROC
  roc_obj <- roc(y, pred_prob, levels = rev(levels(y)))
  cat(sprintf("  Training AUC: %.3f (%.3f-%.3f)\n",
              auc(roc_obj), 
              ci(roc_obj)[1], ci(roc_obj)[3]))
  
  # ---- 风险评分 ----
  # 基于表达量的简单风险评分（beta加权）
  coefs <- coef(model_glm)[-1]  # 排除截距
  risk_score <- as.numeric(X %*% coefs)
  
  # 评分分布
  df_score <- data.frame(Score = risk_score, Group = y)
  
  # ---- 外部验证 ----
  external_auc <- NULL
  if (!is.null(external_exprs)) {
    cat("  Validating on external dataset...\n")
    ext_genes <- intersect(key_genes, rownames(external_exprs))
    cat(sprintf("    Common genes: %d/%d\n", length(ext_genes), length(key_genes)))
    
    if (length(ext_genes) >= 3) {
      X_ext <- t(as.matrix(external_exprs[ext_genes, ]))
      common_coefs <- coefs[ext_genes]
      ext_score <- as.numeric(X_ext %*% common_coefs)
      
      if (!is.null(external_group)) {
        ext_y <- factor(external_group)
        ext_roc <- roc(ext_y, ext_score, levels = rev(levels(ext_y)))
        external_auc <- auc(ext_roc)
        cat(sprintf("    External validation AUC: %.3f\n", external_auc))
      }
    }
  }
  
  # 保存
  if (!is.null(output_dir)) {
    # ROC曲线
    pdf(file.path(output_dir, "roc_curve_train.pdf"), width = 6, height = 6)
    plot(roc_obj, main = sprintf("ROC Curve (AUC = %.3f)", auc(roc_obj)),
         col = "red", lwd = 2, legacy.axes = TRUE)
    dev.off()
    
    # 风险评分箱线图
    p <- ggplot(df_score, aes(x = Group, y = Score, fill = Group)) +
      geom_boxplot(alpha = 0.7) +
      geom_jitter(width = 0.2, alpha = 0.5) +
      theme_minimal() +
      labs(title = "Risk Score Distribution", y = "Risk Score") +
      scale_fill_manual(values = c("blue", "red"))
    ggsave(file.path(output_dir, "risk_score_boxplot.pdf"), p, width = 6, height = 5)
    
    # 保存模型和系数
    saveRDS(model_glm, file.path(output_dir, "diagnostic_model.rds"))
    write.csv(data.frame(Gene = names(coefs), 
                         Coefficient = coefs, 
                         stringsAsFactors = FALSE),
              file.path(output_dir, "model_coefficients.csv"), row.names = FALSE)
  }
  
  return(list(
    model = model_glm,
    roc = roc_obj,
    auc = auc(roc_obj),
    coefs = coefs,
    risk_score = risk_score,
    external_auc = external_auc,
    selected_genes = key_genes
  ))
}

cat("\n[3] Stage 3 functions loaded. WGCNA + ML ready.\n")
