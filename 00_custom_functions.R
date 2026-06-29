# ============================================================================
# 自定义函数补丁 - 替代因R版本不兼容而未安装的包
# ConsensusClusterPlus / immunedeconv / TwoSampleMR 的轻量替代
# ============================================================================

# ---- 自定义 ConsensusClusterPlus（基于hclust + PAM） ----
my_consensus_cluster <- function(data, maxK = 6, reps = 100, 
                                  pItem = 0.8, pFeature = 0.8,
                                  clusterAlg = "hc", distance = "spearman",
                                  seed = 42) {
  cat("[Custom ConsensusCluster] Running...\n")
  set.seed(seed)
  
  n_items <- ncol(data)
  
  # 共识矩阵累积
  consensus_matrices <- list()
  
  for (k in 2:maxK) {
    cat(sprintf("  K=%d, %d reps... ", k, reps))
    
    # 初始化共识矩阵
    cm <- matrix(0, n_items, n_items)
    count_mat <- matrix(0, n_items, n_items)
    rownames(cm) <- colnames(data)
    colnames(cm) <- colnames(data)
    rownames(count_mat) <- colnames(data)
    colnames(count_mat) <- colnames(data)
    
    for (r in 1:reps) {
      # 重抽样样本
      sampled_items <- sample(n_items, round(n_items * pItem), replace = FALSE)
      
      # 重抽样特征
      n_genes <- nrow(data)
      sampled_genes <- sample(n_genes, max(1, round(n_genes * pFeature)), replace = FALSE)
      
      sub_data <- data[sampled_genes, sampled_items, drop = FALSE]
      
      # 聚类
      if (clusterAlg == "hc") {
        if (distance == "spearman") {
          d <- as.dist(1 - cor(sub_data, method = "spearman"))
        } else if (distance == "pearson") {
          d <- as.dist(1 - cor(sub_data, method = "pearson"))
        } else {
          d <- dist(t(sub_data), method = distance)
        }
        hc <- hclust(d, method = "average")
        clusters <- cutree(hc, k)
      } else {
        # PAM
        if (ncol(sub_data) < k) next
        d <- as.dist(1 - cor(sub_data, method = "spearman"))
        clusters <- cluster::pam(d, k, diss = TRUE)$clustering
      }
      
      # 更新共识矩阵
      names(clusters) <- sampled_items
      for (i in sampled_items) {
        for (j in sampled_items) {
          if (i < j) {
            idx_i <- which(rownames(cm) == colnames(data)[i])
            idx_j <- which(colnames(cm) == colnames(data)[j])
            cm[idx_i, idx_j] <- cm[idx_i, idx_j] + as.numeric(clusters[as.character(i)] == clusters[as.character(j)])
            count_mat[idx_i, idx_j] <- count_mat[idx_i, idx_j] + 1
          }
        }
      }
    }
    
    # 归一化
    cm <- cm / pmax(count_mat, 1)
    cm <- cm + t(cm)
    diag(cm) <- 1
    
    consensus_matrices[[k]] <- cm
    cat("done\n")
  }
  
  # 选择最佳K（基于PAC - Proportion of Ambiguous Clustering）
  pac <- numeric(maxK)
  for (k in 2:maxK) {
    cm <- consensus_matrices[[k]]
    cm_upper <- cm[upper.tri(cm)]
    pac[k] <- sum(cm_upper <= 0.3 & cm_upper >= 0.1) / length(cm_upper)
  }
  
  best_k <- which.min(pac[2:maxK]) + 1
  cat(sprintf("  Best K (PAC criterion): %d\n", best_k))
  
  # 最终聚类
  best_cm <- consensus_matrices[[best_k]]
  d_final <- as.dist(1 - best_cm)
  if (clusterAlg == "hc") {
    hc_final <- hclust(d_final, method = "average")
    final_clusters <- cutree(hc_final, best_k)
  } else {
    final_clusters <- cluster::pam(d_final, best_k, diss = TRUE)$clustering
  }
  
  return(list(
    consensus_matrices = consensus_matrices,
    final_clusters = final_clusters,
    optimal_k = best_k,
    pac = pac
  ))
}

# ---- 自定义CIBERSORT近似（已移动到00_ssgsea_pure.R） ----

# ---- 自定义TwoSampleMR（直接使用IEU OpenGWAS API） ----
# 轻量版：直接请求OpenGWAS API获取SNP效应
fetch_gwas_associations <- function(snps, trait_id) {
  cat(sprintf("[OpenGWAS] Fetching %d SNPs for trait %s\n", length(snps), trait_id))
  
  # 构建API URL
  url <- paste0("https://api.ieu.opengwas.io/v1/associations/", trait_id)
  params <- paste(snps, collapse = ",")
  
  # 批量请求（每次100个SNP）
  all_results <- list()
  batch_size <- 100
  for (i in seq(1, length(snps), batch_size)) {
    batch <- snps[i:min(i + batch_size - 1, length(snps))]
    query_url <- paste0(url, "?variants=", paste(batch, collapse = ","))
    cat(sprintf("    Batch %d/%d: %d SNPs\n", 
                ceiling(i/batch_size), ceiling(length(snps)/batch_size), length(batch)))
    
    tryCatch({
      result <- jsonlite::fromJSON(query_url)
      if (!is.null(result$data)) {
        all_results[[length(all_results) + 1]] <- result$data
      }
    }, error = function(e) {
      cat(sprintf("    Error fetching batch: %s\n", e$message))
    })
  }
  
  if (length(all_results) > 0) {
    combined <- do.call(rbind, all_results)
    cat(sprintf("  Retrieved: %d associations\n", nrow(combined)))
    return(combined)
  } else {
    cat("  Warning: No data retrieved\n")
    return(NULL)
  }
}

# 简化的IVW MR
run_simple_ivw <- function(beta_exposure, se_exposure, beta_outcome, se_outcome) {
  # IVW estimate (fixed-effects)
  w <- 1 / (se_outcome^2)
  beta_ivw <- sum(w * beta_outcome * beta_exposure) / sum(w * beta_exposure^2)
  se_ivw <- sqrt(1 / sum(w * beta_exposure^2))
  z <- beta_ivw / se_ivw
  p <- 2 * pnorm(-abs(z))
  
  # Cochran's Q
  q_stat <- sum(w * (beta_outcome - beta_ivw * beta_exposure)^2)
  q_df <- length(beta_exposure) - 1
  q_p <- pchisq(q_stat, q_df, lower.tail = FALSE)
  
  return(list(
    method = "IVW (fixed-effects)",
    beta = beta_ivw,
    se = se_ivw,
    pval = p,
    OR = exp(beta_ivw),
    OR_lower = exp(beta_ivw - 1.96 * se_ivw),
    OR_upper = exp(beta_ivw + 1.96 * se_ivw),
    Cochran_Q = q_stat,
    Cochran_Q_pval = q_p
  ))
}

# 加权中位数MR
run_simple_weighted_median <- function(beta_exposure, se_exposure, beta_outcome, se_outcome) {
  w <- 1 / (se_outcome^2)
  n <- length(beta_exposure)
  ratios <- beta_outcome / beta_exposure
  se_ratios <- se_outcome / abs(beta_exposure)
  
  # 加权中位数
  order_idx <- order(ratios)
  sorted_ratios <- ratios[order_idx]
  sorted_w <- w[order_idx]
  sorted_se <- se_ratios[order_idx]
  
  cum_w <- cumsum(sorted_w) / sum(sorted_w)
  med_idx <- which(cum_w >= 0.5)[1]
  beta_med <- sorted_ratios[med_idx]
  
  # Bootstrap SE
  set.seed(42)
  boot_betas <- replicate(1000, {
    boot_idx <- sample(n, n, replace = TRUE)
    boot_ratios <- beta_outcome[boot_idx] / beta_exposure[boot_idx]
    boot_w <- w[boot_idx]
    boot_order <- order(boot_ratios)
    boot_cum <- cumsum(boot_w[boot_order]) / sum(boot_w)
    boot_med <- which(boot_cum >= 0.5)[1]
    boot_ratios[boot_order][boot_med]
  })
  
  se_med <- sd(boot_betas, na.rm = TRUE)
  p_med <- 2 * pnorm(-abs(beta_med / se_med))
  
  return(list(
    method = "Weighted median",
    beta = beta_med, se = se_med, pval = p_med,
    OR = exp(beta_med),
    OR_lower = exp(beta_med - 1.96 * se_med),
    OR_upper = exp(beta_med + 1.96 * se_med)
  ))
}

cat("[Custom Functions Patch] Loaded successfully.\n")
cat(sprintf("  - Consensus clustering (replaces ConsensusClusterPlus)\n"))
cat(sprintf("  - Immune deconvolution with marker genes (replaces immunedeconv/CIBERSORT)\n"))
cat(sprintf("  - IVW + Weighted median MR (replaces TwoSampleMR)\n"))
cat(sprintf("  - OpenGWAS API fetch (replaces ieugwasr)\n"))
