# ============================================================================
# 纯R实现的 ssGSEA（取代GSVA包，避免magick依赖问题）
# ============================================================================

# ssGSEA: 单样本基因集富集分析
# 对每个样本独立计算每个基因集的富集分数
run_ssgsea_pure <- function(expr_mat, gene_sets, alpha = 0.25, 
                             min_genes = 5, max_genes = 1000) {
  cat("[ssGSEA] Computing enrichment scores...\n")
  
  # 确保基因集在表达矩阵中
  filtered_sets <- list()
  for (nm in names(gene_sets)) {
    genes <- intersect(gene_sets[[nm]], rownames(expr_mat))
    if (length(genes) >= min_genes && length(genes) <= max_genes) {
      filtered_sets[[nm]] <- genes
    }
  }
  cat(sprintf("  Filtered gene sets: %d / %d\n", length(filtered_sets), length(gene_sets)))
  
  # 对每个样本计算ssGSEA
  n_sets <- length(filtered_sets)
  n_samples <- ncol(expr_mat)
  scores <- matrix(NA, nrow = n_sets, ncol = n_samples)
  rownames(scores) <- names(filtered_sets)
  colnames(scores) <- colnames(expr_mat)
  
  for (s in 1:n_samples) {
    if (s %% 50 == 0) cat(sprintf("    Processing sample %d/%d\n", s, n_samples))
    
    # 当前样本的表达值，降序排列
    sample_expr <- expr_mat[, s]
    ranked <- sort(sample_expr, decreasing = TRUE)
    ranked_genes <- names(ranked)
    ranks <- setNames(seq_along(ranked), ranked_genes)
    n_genes_total <- length(ranked)
    
    for (gs_idx in seq_along(filtered_sets)) {
      set_genes <- filtered_sets[[gs_idx]]
      gs_name <- names(filtered_sets)[gs_idx]
      
      # 找到基因集基因在排序列表中的位置
      hit_indices <- ranks[intersect(set_genes, ranked_genes)]
      
      if (length(hit_indices) < min_genes) {
        scores[gs_idx, s] <- 0
        next
      }
      
      # 计算加权富集分数
      # KS-like random walk
      n_hits <- length(hit_indices)
      n_miss <- n_genes_total - n_hits
      
      # 权重：表达值的秩次幂
      hit_weights <- (n_genes_total - hit_indices + 1)^alpha
      
      # 归一化因子
      norm_hit <- sum(abs(hit_weights))
      norm_miss <- 1 / n_miss
      
      # 累积和
      step_hit <- hit_weights / norm_hit
      step_miss <- rep(norm_miss, n_miss)
      
      # 构建行走路径
      pos <- 1
      walk <- numeric(n_genes_total)
      hit_idx_vec <- sort(hit_indices)
      
      hit_ptr <- 1
      
      for (i in 1:n_genes_total) {
        if (hit_ptr <= n_hits && i == hit_idx_vec[hit_ptr]) {
          walk[i] <- step_hit[hit_ptr]
          hit_ptr <- hit_ptr + 1
        } else {
          walk[i] <- -norm_miss
        }
      }
      
      walk_cumsum <- cumsum(walk)
      es <- max(abs(walk_cumsum))
      scores[gs_idx, s] <- es * sign(walk_cumsum[length(walk_cumsum)])
    }
  }
  
  cat(sprintf("  ssGSEA complete: %d pathways x %d samples\n", nrow(scores), ncol(scores)))
  return(scores)
}

# 构建代谢通路基因集（from msigdbr, or use built-in KEGG metabolism genes）
get_metabolic_gene_sets <- function() {
  cat("[Metabolic Gene Sets] ")
  
  # 如果msigdbr可用
  if (requireNamespace("msigdbr", quietly = TRUE)) {
    library(msigdbr)
    kegg <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG")
    
    metabolic_keywords <- c("GLYCOLYSIS", "OXIDATIVE_PHOSPHORYLATION", 
                            "TCA_CYCLE", "FATTY_ACID", "AMINO_ACID", 
                            "GLUCOSE", "PENTOSE", "PYRUVATE",
                            "BIOSYNTHESIS", "DEGRADATION_METABOLISM",
                            "METABOLISM", "LIPID", "CARBON", "GLUTATHIONE")
    
    metabolic_pathways <- unique(kegg$gs_name)
    selected <- grep(paste(metabolic_keywords, collapse = "|"), 
                     metabolic_pathways, value = TRUE, ignore.case = TRUE)
    
    gene_sets <- list()
    for (gs in selected) {
      genes <- unique(kegg$gene_symbol[kegg$gs_name == gs])
      gene_sets[[gs]] <- genes
    }
    cat(sprintf("Loaded %d KEGG metabolic pathways from MSigDB\n", length(gene_sets)))
    
  } else {
    # 内置关键代谢通路（手动精选）
    cat("Using built-in metabolic pathways\n")
    gene_sets <- list(
      KEGG_GLYCOLYSIS_GLUCONEOGENESIS = c("HK1","HK2","HK3","GCK","GPI","PFKL","PFKM","PFKP","ALDOA","ALDOB","ALDOC","TPI1","GAPDH","PGK1","PGK2","PGAM1","PGAM2","ENO1","ENO2","ENO3","PKLR","PKM","LDHA","LDHB","LDHC","ADH1A","ADH1B","ADH1C","ADH4","ADH5","ADH6","ADH7","ALDH2","ALDH1A1","ALDH1A2","ALDH1A3","ALDH3A1","ALDH3A2","ALDH3B1","ALDH3B2","ALDH9A1","ALDH1B1","ALDH7A1","ALDH4A1","ALDH6A1","ALDH8A1","AKR1A1","PCK1","PCK2","FBP1","FBP2"),
      KEGG_OXIDATIVE_PHOSPHORYLATION = c("NDUFV1","NDUFV2","NDUFV3","NDUFA1","NDUFA2","NDUFA3","NDUFA4","NDUFA5","NDUFA6","NDUFA7","NDUFA8","NDUFA9","NDUFA10","NDUFA11","NDUFA12","NDUFA13","NDUFB1","NDUFB2","NDUFB3","NDUFB4","NDUFB5","NDUFB6","NDUFB7","NDUFB8","NDUFB9","NDUFB10","NDUFB11","NDUFS1","NDUFS2","NDUFS3","NDUFS4","NDUFS5","NDUFS6","NDUFS7","NDUFS8","SDHA","SDHB","SDHC","SDHD","UQCRFS1","UQCRC1","UQCRC2","UQCRH","UQCRB","UQCRQ","CYC1","CYCS","COX5A","COX5B","COX6A1","COX6A2","COX6B1","COX6B2","COX6C","COX7A1","COX7A2","COX7A2L","COX7B","COX7C","COX8A","ATP5A1","ATP5B","ATP5C1","ATP5D","ATP5E","ATP5F1","ATP5G1","ATP5G2","ATP5G3","ATP5H","ATP5I","ATP5J","ATP5J2","ATP5L","ATP5O","ATP6V1A","ATP6V1B1","ATP6V1B2","ATP6V1C1","ATP6V1C2","ATP6V1D","ATP6V1E1","ATP6V1E2","ATP6V1F","ATP6V1G1","ATP6V1G2","ATP6V1H"),
      KEGG_TCA_CYCLE = c("CS","ACLY","ACO1","ACO2","IDH1","IDH2","IDH3A","IDH3B","IDH3G","OGDH","DLST","SUCLG1","SUCLG2","SUCLA2","SDHA","SDHB","SDHC","SDHD","FH","MDH1","MDH2","PC","PCK1","PCK2","PDHA1","PDHA2","PDHB","DLAT","DLD"),
      KEGG_FATTY_ACID_METABOLISM = c("ACSL1","ACSL3","ACSL4","ACSL5","ACSL6","ACOT1","ACOT2","ACOT4","ACOT6","ACOT8","ACOT11","ACOT12","ACSS1","ACSS2","ACACA","ACACB","FASN","SCD","SCD5","FADS1","FADS2","FADS3","ELOVL1","ELOVL2","ELOVL3","ELOVL4","ELOVL5","ELOVL6","ELOVL7","HADHA","HADHB","ACADM","ACADL","ACADVL","ACADS","ACADSB","ACAD9","ACAD10","ACAD11","ECHS1","ECH1","HMGCL","HMGCS1","HMGCS2","ACAT1","ACAT2","MUT","MMAA","MMAB"),
      KEGG_PENTOSE_PHOSPHATE = c("G6PD","PGLS","PGL","RPIA","RPE","TKT","TALDO1","PFKL","PFKM","PFKP","ALDOA","ALDOB","ALDOC","FBP1","FBP2","PRPS1","PRPS2","PRPS1L1","RBKS","XYLB","DERA"),
      KEGG_PURINE_METABOLISM = c("PRPS1","PRPS2","PPAT","GART","PFAS","PAICS","ADSL","ATIC","IMPDH1","IMPDH2","GMPS","GDA","ADAL","NP","PNP","GUK1","GUCA1A","GUCA1B","GUCA2A","GUCA2B","APRT","HPRT1","ADA","ADK","AMPD1","AMPD2","AMPD3","AK1","AK2","AK3","AK4","AK5","AK7","CMPK1","CMPK2","GMPR","GMPR2","NT5E","NT5C1A","NT5C1B","NT5C2","NT5C3A","NT5C3B","NT5M","NUDT5","NUDT15","NUDT16","NUDT18","NUDT9","DCK","DGUOK","TK1","TK2","TYK1"),
      KEGG_GLUTATHIONE_METABOLISM = c("GCLC","GCLM","GSR","GSS","GPX1","GPX2","GPX3","GPX4","GPX5","GPX6","GPX7","GPX8","GSTO1","GSTO2","GSTZ1","GSTA1","GSTA2","GSTA3","GSTA4","GSTA5","GSTK1","GSTM1","GSTM2","GSTM3","GSTM4","GSTM5","GSTP1","GSTT1","GSTT2","GSTT2B","GSTT4","MGST1","MGST2","MGST3","GGT1","GGT5","GGT7","GGTLC1","GGTLC2","GGTLC3","GGACT","OPLAH","ANPEP","LAP3","RPS19","GLRX","GLRX2","GLRX3","GLRX5","TXNRD1","TXNRD2","TXNRD3"),
      KEGG_AMINO_ACID_METABOLISM = c("GLUD1","GLUD2","GLUL","GLS","GLS2","GPT","GPT2","GOT1","GOT2","GPT2","BCAT1","BCAT2","BCKDHA","BCKDHB","DBT","DLD","ALDH6A1","HMGCL","HMGCS1","ACAT1","ACAT2","MUT","MCM","MCCC1","MCCC2","AUH","PCCA","PCCB","HADHA","HADHB","ACADS","ACADM","ACADL","ACADVL","ECHS1","ECH1","HADH","HSD17B10"),
      REACTOME_GLYCOLYSIS = c("HK1","HK2","HK3","GCK","GPI","PFKL","PFKM","PFKP","ALDOA","ALDOB","ALDOC","TPI1","GAPDH","PGK1","PGK2","PGAM1","PGAM2","ENO1","ENO2","ENO3","PKLR","PKM","LDHA","LDHB","LDHC","ADH1A","ADH1B","ADH1C","ADH4","ADH5","ADH6","ADH7","ALDH2","ALDH1A1","ALDH1A2","ALDH1A3","ALDH3A1","ALDH3A2","ALDH3B1","ALDH3B2","ALDH9A1","ALDH1B1","ALDH7A1","ALDH4A1","ALDH6A1","ALDH8A1","AKR1A1"),
      REACTOME_TCA_CYCLE = c("CS","ACO1","ACO2","IDH1","IDH2","IDH3A","IDH3B","IDH3G","OGDH","DLD","DLST","SUCLG1","SUCLG2","SUCLA2","SDHA","SDHB","SDHC","SDHD","FH","MDH1","MDH2","PC","PDHA1","PDHA2","PDHB","DLAT","PDK1","PDK2","PDK3","PDK4","PDP1","PDP2"),
      REACTOME_OXIDATIVE_PHOSPHORYLATION = c("NDUFV1","NDUFV2","NDUFV3","NDUFA1","NDUFA2","NDUFA3","NDUFA4","NDUFA5","NDUFA6","NDUFA7","NDUFA8","NDUFA9","NDUFA10","NDUFA11","NDUFA12","NDUFA13","NDUFB1","NDUFB2","NDUFB3","NDUFB4","NDUFB5","NDUFB6","NDUFB7","NDUFB8","NDUFB9","NDUFB10","NDUFB11","NDUFS1","NDUFS2","NDUFS3","NDUFS4","NDUFS5","NDUFS6","NDUFS7","NDUFS8","SDHA","SDHB","SDHC","SDHD","UQCRFS1","UQCRC1","UQCRC2","UQCRH","UQCRB","UQCRQ","CYC1","CYCS","COX4I1","COX4I2","COX5A","COX5B","COX6A1","COX6A2","COX6B1","COX6B2","COX6C","COX7A1","COX7A2","COX7A2L","COX7B","COX7C","COX8A","ATP5A1","ATP5B","ATP5C1","ATP5D","ATP5E","ATP5F1","ATP5G1","ATP5G2","ATP5G3","ATP5H","ATP5I","ATP5J","ATP5J2","ATP5L","ATP5O"),
      REACTOME_FATTY_ACID_METABOLISM = c("ACSL1","ACSL3","ACSL4","ACSL5","ACSL6","FASN","SCD","FADS1","FADS2","ELOVL1","ELOVL2","ELOVL3","ELOVL4","ELOVL5","ELOVL6","HADHA","HADHB","ACADM","ACADL","ACADVL","ACADS","ECHS1","ECH1","HMGCL","HMGCS1","ACAT1","ACAT2","CPT1A","CPT1B","CPT1C","CPT2","SLC25A20","ACOX1","ACOX2","ACOX3","ACOXL","PPARA","PPARD","PPARG","ACAD11","ACAD9","ACAD10","ACADSB","ECI1","ECI2","PECR","HSD17B4","HSD17B8","DECR1","DECR2")
    )
  }
  return(gene_sets)
}

# 免疫细胞标记基因的ssGSEA评分
immune_signatures <- list(
  B_cells_naive = c("MS4A1", "CD79A", "CD79B", "PAX5", "BACH2", "BANK1", "CD19", "CD22", "BLK", "BLNK"),
  B_cells_memory = c("CD27", "CD38", "BCL6", "AICDA", "CR2", "CD40", "TNFRSF13B", "TNFRSF13C", "POU2AF1", "BCL2"),
  Plasma_cells = c("MZB1", "SDC1", "XBP1", "PRDM1", "IRF4", "CD38", "TNFRSF17", "POU2F2", "SPIB"),
  T_cells_CD8 = c("CD8A", "CD8B", "GZMB", "PRF1", "GZMK", "GZMA", "GZMH", "NKG7", "CCL5", "CST7"),
  T_cells_CD4_naive = c("CCR7", "SELL", "TCF7", "LEF1", "IL7R", "CD27", "CD28", "MAL", "SATB1", "FOXP1"),
  T_cells_CD4_memory = c("CD44", "IL7R", "CCR6", "CXCR3", "CCR4", "CD40LG", "IL2", "IFNG", "TNF", "TBX21"),
  T_cells_regulatory = c("FOXP3", "IL2RA", "CTLA4", "TIGIT", "IKZF2", "IKZF4", "TNFRSF18", "TNFRSF4", "CD5", "ENTPD1"),
  T_cells_gamma_delta = c("TRDC", "TRGC1", "TRGC2", "TRDV1", "TRDV2", "TRDV3", "KLRG1", "KLRD1", "FCGR3A", "CD16A"),
  NK_cells = c("NKG7", "KLRD1", "KLRC1", "NCR1", "FCGR3A", "KLRK1", "KIR2DL1", "KIR3DL1", "SH2D1B", "XCL1"),
  NK_cells_activated = c("IFNG", "TNF", "CSF2", "CCL3", "CCL4", "CCL5", "GZMB", "PRF1", "FASLG", "TNFRSF9"),
  Monocytes_M0 = c("CD14", "FCGR3A", "CSF1R", "CD68", "CX3CR1", "CD33", "ITGAM", "ITGAX", "S100A8", "S100A9"),
  Monocytes_M1 = c("IL12B", "IL6", "TNF", "CXCL9", "CXCL10", "CCL5", "NOS2", "IRF5", "IL1A", "IL1B"),
  Monocytes_M2 = c("IL10", "MRC1", "CD163", "CCL22", "CCL17", "CD206", "TGM2", "PPARG", "IL4R", "CCL18"),
  Macrophages = c("CD68", "CD163", "ITGAM", "CSF1R", "CTSK", "CD14", "MRC1", "CD64", "FCGR1A", "MARCO"),
  DC_myeloid = c("CD1C", "FCER1A", "CLEC10A", "ITGAX", "IRF4", "CD11C", "BDCA1", "CD1A", "CD1B", "CD1D"),
  DC_plasmacytoid = c("IL3RA", "CLEC4C", "TCF4", "IRF7", "IRF8", "LILRA4", "TLR7", "TLR9", "RUNX2", "SLC15A4"),
  Neutrophils = c("ELANE", "MPO", "CEACAM8", "FCGR3B", "CSF3R", "CXCR1", "CXCR2", "CD177", "MMP8", "MMP9"),
  Mast_cells = c("KIT", "MS4A2", "TPSAB1", "CPA3", "HDC", "GATA2", "FCER1A", "FCER1G", "CMA1", "CTSG"),
  Eosinophils = c("CLC", "PRG2", "EPX", "IL5RA", "CCR3", "RNASE2", "RNASE3", "SIGLEC8", "HRH4", "PAF4"),
  Endothelial = c("PECAM1", "VWF", "CDH5", "CD34", "KDR", "FLT1", "ICAM1", "VCAM1", "SELE", "ENG"),
  Fibroblasts = c("COL1A1", "COL1A2", "DCN", "LUM", "FAP", "THY1", "PDGFRA", "PDGFRB", "ACTA2", "S100A4")
)

# 使用ssGSEA进行免疫去卷积
run_custom_immune_deconv <- function(exprs_mat) {
  cat("[Immune Deconvolution] Using ssGSEA with cell-type marker genes\n")
  
  # 筛选有足够标记基因的细胞类型
  available <- list()
  min_markers <- 3
  for (ct in names(immune_signatures)) {
    genes <- intersect(immune_signatures[[ct]], rownames(exprs_mat))
    if (length(genes) >= min_markers) {
      available[[ct]] <- genes
    }
  }
  cat(sprintf("  Cell types with sufficient markers (>=%d): %d\n", min_markers, length(available)))
  
  # 运行ssGSEA
  scores <- run_ssgsea_pure(exprs_mat, available)
  
  cat(sprintf("  Result: %d cell types x %d samples\n", nrow(scores), ncol(scores)))
  return(scores)
}

cat("[Pure R ssGSEA] Alternative loaded (replaces GSVA + magick)\n")
