# ============================================================================
# 脓毒症免疫代谢分型 & 关键靶点识别 - 生信分析主流程
# Stage 1: 多组学数据下载与预处理
# ============================================================================
# 训练集: GSE65682, GSE95233 | 验证集: GSE13904 | 单细胞: GSE167363
# ============================================================================

suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
  library(data.table)
  library(dplyr)
  library(tibble)
  library(Biobase)
})

PROJECT <- "H:/data/.openclaw/workspace/sepsis_project"
setwd(PROJECT)

# ---- 1.1 下载GEO数据集 ----
download_geo <- function(gse_id, dir_path) {
  cat(sprintf("\n[1.1] Downloading %s ...\n", gse_id))
  dir_path <- file.path(dir_path, gse_id)
  dir.create(dir_path, showWarnings = FALSE, recursive = TRUE)
  
  # 检查是否已有下载
  gset_file <- file.path(dir_path, sprintf("%s_series_matrix.txt.gz", gse_id))
  if (file.exists(gset_file)) {
    cat(sprintf("  %s already exists, loading from cache\n", gse_id))
    gset <- getGEO(filename = gset_file, GSEMatrix = TRUE)
  } else {
    gset <- getGEO(gse_id, GSEMatrix = TRUE, destdir = dir_path, AnnotGPL = TRUE)
  }
  return(gset)
}

# 下载各数据集
geo_sets <- list(
  train = c("GSE65682", "GSE95233"),
  valid = "GSE13904",
  single_cell = "GSE167363"
)

# 实际下载（注释掉避免意外重复下载，手动控制）
# gse65682 <- download_geo("GSE65682", "data/geo")
# gse95233 <- download_geo("GSE95233", "data/geo")
# gse13904 <- download_geo("GSE13904", "data/geo")

cat("\n[1.1] GEO datasets ready for download\n")

# ---- 1.2 表达矩阵提取与标准化 ----
extract_exprs <- function(gset, gse_id) {
  cat(sprintf("\n[1.2] Processing %s expression matrix\n", gse_id))
  
  # 取第一个GPL平台
  gsm <- gset[[1]]
  
  # 提取表达矩阵
  exprs_mat <- exprs(gsm)
  pdata <- pData(gsm)
  fdata <- fData(gsm)
  
  # 检查是否需要log2转换
  qx <- as.numeric(quantile(as.vector(exprs_mat), na.rm = TRUE, probs = c(0, 0.25, 0.5, 0.75, 0.99)))
  if (qx[5] > 100) {
    cat(sprintf("  Max quantile=%.1f > 100, applying log2 transformation\n", qx[5]))
    exprs_mat <- log2(exprs_mat + 1)
  }
  
  # 注释探针 -> 基因名
  # 尝试多种注释列
  symbol_col <- NULL
  possible_cols <- c("Symbol", "GENE_SYMBOL", "Gene symbol", "GeneSymbol", 
                     "Symbol", "Gene ID", "GENE", "gene_symbol")
  for (col in possible_cols) {
    if (col %in% colnames(fdata)) {
      symbol_col <- col
      break
    }
  }
  
  if (is.null(symbol_col)) {
    cat("  Warning: No gene symbol column found, using first annotation column\n")
    # 尝试从平台注释中获取
    platform_cols <- colnames(fdata)
    cat(sprintf("  Available columns: %s\n", paste(head(platform_cols, 10), collapse=", ")))
    symbol_col <- platform_cols[1]
  }
  
  # 提取基因名并去重复（取均值）
  genes <- fdata[[symbol_col]]
  valid_idx <- !is.na(genes) & genes != "" & genes != "---"
  exprs_mat <- exprs_mat[valid_idx, ]
  genes <- genes[valid_idx]
  
  # 多探针取均值
  exprs_df <- as.data.frame(exprs_mat)
  exprs_df$Gene <- genes
  exprs_agg <- aggregate(. ~ Gene, data = exprs_df, FUN = mean, na.rm = TRUE)
  rownames(exprs_agg) <- exprs_agg$Gene
  exprs_agg$Gene <- NULL
  
  cat(sprintf("  Final matrix: %d genes x %d samples\n", nrow(exprs_agg), ncol(exprs_agg)))
  
  # 提取phenotype信息
  cat(sprintf("  Phenotype columns: %s\n", paste(head(colnames(pdata), 10), collapse=", ")))
  
  return(list(exprs = exprs_agg, pdata = pdata))
}

cat("\n[1.2] Expression extraction function ready\n")

# ---- 1.3 提取临床信息 ----
# 脓毒症 vs 对照, 28天生存信息
extract_clinical <- function(pdata, gse_id) {
  cat(sprintf("\n[1.3] Extracting clinical data from %s\n", gse_id))
  
  # 尝试找疾病状态和预后列
  all_cols <- colnames(pdata)
  cat(sprintf("  Total phenotype columns: %d\n", length(all_cols)))
  
  # 输出标题行方便识别
  title_col <- grep("title|characteristics", all_cols, ignore.case = TRUE, value = TRUE)
  for (tc in title_col) {
    cat(sprintf("  %s: %s\n", tc, paste(head(as.character(pdata[[tc]]), 3), collapse=" | ")))
  }
  
  return(pdata)
}

cat("\n[1] Stage 1 functions loaded. Ready to process.\n")
