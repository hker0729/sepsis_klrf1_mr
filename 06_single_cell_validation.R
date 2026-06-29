# Stage 7: Single-cell RNA-seq validation (GSE167363)
# PBMC 10X scRNA-seq: 2 healthy controls + 10 sepsis/septic shock samples
# Validate 12 consensus gene expression + immune cell type distribution

PROJECT <- "H:/data/.openclaw/workspace/sepsis_project"
setwd(PROJECT)

OUT <- "output/07_single_cell"
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

cat("===============================================================\n")
cat("STAGE 7: SINGLE-CELL VALIDATION |", Sys.time(), "\n")
cat("GSE167363 | 12 samples\n")
cat("===============================================================\n\n")

# ================================================================
# 0. Check packages
# ================================================================
for (pkg in c("Seurat","ggplot2","data.table","Matrix","dplyr","patchwork")) {
  if (!requireNamespace(pkg, quietly=TRUE)) {
    stop(sprintf("Package '%s' not installed!", pkg))
  }
}

library(Seurat); library(ggplot2); library(data.table)
library(Matrix); library(dplyr); library(patchwork); library(harmony)

# ================================================================
# 1. Define sample metadata
# ================================================================
DATA_DIR <- "data/geo/GSE167363/GSE167363_RAW"

samples <- data.table(
  gsm = c("GSM5102900","GSM5102901","GSM5102902","GSM5102903",
          "GSM5102904","GSM5102905","GSM5511351","GSM5511352",
          "GSM5511353","GSM5511354","GSM5511355","GSM5511356"),
  name = c("HC1","HC2","P25_T0","P25_T6","P50_T0","P50_T6",
           "NSES_T0","NSES_T6","S2_T0","S2_T6","S3_T0","S3_T6"),
  group = c("Healthy","Healthy","Sepsis","Sepsis","Sepsis","Sepsis",
            "NSES","NSES","SS","SS","SS","SS"),
  sepsis = c("Control","Control","Sepsis","Sepsis","Sepsis","Sepsis",
             "Control","Control","Sepsis","Sepsis","Sepsis","Sepsis"),
  time = c("NA","NA","T0","T6","T0","T6","T0","T6","T0","T6","T0","T6")
)  # SS=Septic Shock, NSES=Non-Septic Shock

cat("=== Sample Metadata ===\n")
print(samples)
cat(sprintf("\n%d samples, %d healthy, %d sepsis\n", nrow(samples),
            sum(samples$group=="Healthy"), sum(samples$group!="Healthy")))

# ================================================================
# 2. Load 10X data
# ================================================================
cat("\n=== Loading 10X data ===\n")

seurat_list <- list()
for (i in 1:nrow(samples)) {
  s <- samples[i]
  prefix <- file.path(DATA_DIR, s$gsm)
  
  cat(sprintf("  %s (%s)... ", s$name, s$group))
  
  # Read 10X data (barcodes.tsv.gz, features.tsv.gz, matrix.mtx.gz)
  counts <- tryCatch({
    ReadMtx(
      mtx = paste0(prefix, "_", s$name, "_matrix.mtx.gz"),
      cells = paste0(prefix, "_", s$name, "_barcodes.tsv.gz"),
      features = paste0(prefix, "_", s$name, "_features.tsv.gz"),
      feature.column = 2
    )
  }, error=function(e) {
    cat("ERROR:", e$message[1], "\n")
    return(NULL)
  })
  
  if (is.null(counts)) next
  
  # Create Seurat object
  obj <- CreateSeuratObject(counts = counts, project = s$name,
                            min.cells = 3, min.features = 200)
  obj$sample <- s$name
  obj$group <- s$group
  obj$sepsis <- s$sepsis
  obj$time <- s$time
  
  # QC metrics
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  
  n_cells <- ncol(obj)
  n_genes <- nrow(obj)
  med_UMI <- median(obj$nCount_RNA)
  med_feat <- median(obj$nFeature_RNA)
  mt_pct <- median(obj$percent.mt)
  
  cat(sprintf("%d cells, %d genes, UMI=%.0f, feature=%.0f, MT=%.1f%%\n",
              n_cells, n_genes, med_UMI, med_feat, mt_pct))
  
  seurat_list[[s$name]] <- obj
}

cat(sprintf("\n  Loaded %d / %d samples\n", length(seurat_list), nrow(samples)))

# ================================================================
# 3. QC filtering
# ================================================================
cat("\n=== QC filtering ===\n")

seurat_qc <- list()
for (name in names(seurat_list)) {
  obj <- seurat_list[[name]]
  
  # Filter: keep cells with 200-5000 features, <20% MT
  cells_before <- ncol(obj)
  obj <- subset(obj, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 &
                  percent.mt < 20 & nCount_RNA < 30000)
  
  # Downsample to max 2000 cells per sample (memory constraint)
  MAX_CELLS <- 2000
  if (ncol(obj) > MAX_CELLS) {
    set.seed(42)
    cells_keep <- sample(colnames(obj), MAX_CELLS)
    obj <- subset(obj, cells = cells_keep)
  }
  
  cells_after <- ncol(obj)
  
  cat(sprintf("  %s: %d → %d cells (%.1f%% retained)\n",
              name, cells_before, cells_after, 100*cells_after/cells_before))
  
  cat(sprintf("  %s: %d → %d cells (%.1f%% retained)\n",
              name, cells_before, cells_after, 100*cells_after/cells_before))
  
  # Normalize + find HVGs
  obj <- NormalizeData(obj, verbose=FALSE)
  obj <- FindVariableFeatures(obj, selection.method="vst", nfeatures=2000, verbose=FALSE)
  
  seurat_qc[[name]] <- obj
}
gc()
cat(sprintf("  QC complete: median %.0f cells per sample\n", 
            median(sapply(seurat_qc, ncol))))
saveRDS(seurat_qc, file.path(OUT, "seurat_list_qc.rds"))
cat("  Saved: seurat_list_qc.rds\n")

# ================================================================
# 4. Integration (LogNormalize + harmony)
# ================================================================
cat("\n=== Integration ===\n")

# Merge all samples
seurat_merged <- merge(
  x = seurat_qc[[1]], 
  y = seurat_qc[-1],
  add.cell.ids = names(seurat_qc)
)

cat(sprintf("  Merged: %d genes × %d cells\n", nrow(seurat_merged), ncol(seurat_merged)))

# Normalize + scale + PCA
cat("  Normalizing + scaling + PCA...\n")
DefaultAssay(seurat_merged) <- "RNA"
seurat_merged <- NormalizeData(seurat_merged, verbose=FALSE)
seurat_merged <- FindVariableFeatures(seurat_merged, nfeatures=3000, verbose=FALSE)
# On large datasets, skip ScaleData regression for speed/memory
# Save the VariableFeatures for downstream use
var_feats <- VariableFeatures(seurat_merged)
# Directly run PCA on scaled data without regression
seurat_merged <- ScaleData(seurat_merged, features=var_feats, verbose=FALSE)
seurat_merged <- RunPCA(seurat_merged, npcs=30, verbose=FALSE,
                        features=var_feats)

# Harmony integration
# Note: harmony 2.0.5 does NOT accept reduction="pca" argument
cat("  Running Harmony...\n")
seurat_merged <- RunHarmony(seurat_merged, group.by.vars = "sample")
cat(sprintf("  Harmony dimensions: %d\n", ncol(Embeddings(seurat_merged, "harmony"))))

# UMAP + clustering on Harmony embedding
seurat_merged <- RunUMAP(seurat_merged, reduction="harmony", dims=1:30, verbose=FALSE)
seurat_merged <- FindNeighbors(seurat_merged, reduction="harmony", dims=1:30, verbose=FALSE)
seurat_merged <- FindClusters(seurat_merged, resolution=0.5, verbose=FALSE)

saveRDS(seurat_merged, file.path(OUT, "seurat_integrated.rds"))
cat("  Saved: seurat_integrated.rds\n")

# Rename for downstream
seurat_int <- seurat_merged
rm(seurat_merged); gc()

# ================================================================
# 5. UMAP visualization
# ================================================================
cat("\n=== UMAP plots ===\n")

# By cluster
p1 <- DimPlot(seurat_int, label=TRUE, pt.size=0.3) + ggtitle("Clusters")
ggsave(file.path(OUT, "umap_clusters.pdf"), p1, width=8, height=6)

# By group
p2 <- DimPlot(seurat_int, group.by="group", pt.size=0.3) + ggtitle("Group")
ggsave(file.path(OUT, "umap_group.pdf"), p2, width=8, height=6)

# By sepsis vs control
p3 <- DimPlot(seurat_int, group.by="sepsis", pt.size=0.3) + ggtitle("Sepsis vs Control")
ggsave(file.path(OUT, "umap_sepsis.pdf"), p3, width=8, height=6)

# By sample
p4 <- DimPlot(seurat_int, group.by="sample", pt.size=0.1) + ggtitle("Sample") + NoLegend()
ggsave(file.path(OUT, "umap_sample.pdf"), p4, width=10, height=8)

cat("  UMAP plots saved\n")

# ================================================================
# 6. Cell type annotation (manual marker-based)
# ================================================================
cat("\n=== Cell type annotation ===\n")

# Known PBMC markers
markers <- list(
  "CD14+ Mono" = c("CD14", "FCGR3A", "LYZ", "S100A8", "CTSS"),
  "CD16+ Mono" = c("FCGR3A", "CD16", "MS4A7"),
  "DC_myeloid" = c("FCER1A", "CLEC10A", "CD1C"),
  "DC_plasmacytoid" = c("IL3RA", "GZMB", "TCF4", "CLEC4C"),
  "NK" = c("GNLY", "NKG7", "KLRD1", "KLRC1"),
  "CD4+ T" = c("CD3D", "CD3E", "CD4", "IL7R"),
  "CD8+ T" = c("CD3D", "CD3E", "CD8A", "CD8B", "GZMK"),
  "B" = c("CD19", "MS4A1", "CD79A", "PAX5"),
  "Plasma" = c("MZB1", "SDC1", "JCHAIN", "IGHG1"),
  "Megakaryocyte" = c("PPBP", "PF4", "ITGA2B")
)

# Score each cluster for each cell type
DefaultAssay(seurat_int) <- "RNA"
avg_expr <- AverageExpression(seurat_int, assays="RNA", group.by="seurat_clusters")
avg_expr <- avg_expr$RNA

cluster_annotations <- data.table(cluster = levels(seurat_int$seurat_clusters))

for (type in names(markers)) {
  gene_markers <- markers[[type]]
  gene_markers <- gene_markers[gene_markers %in% rownames(avg_expr)]
  if (length(gene_markers) > 0) {
    scores <- colMeans(avg_expr[gene_markers, , drop=FALSE])
    cluster_annotations[[type]] <- scores
  }
}

# Assign cell type: for each cluster, find the best matching type
annot_matrix <- as.matrix(cluster_annotations[, -1])
rownames(annot_matrix) <- cluster_annotations$cluster
best_type <- apply(annot_matrix, 1, function(x) names(which.max(x)))
best_score <- apply(annot_matrix, 1, max)

cluster_annotations$cell_type <- best_type
cluster_annotations$score <- round(best_score, 2)

cat("  Cluster annotations:\n")
print(cluster_annotations[, .(cluster, cell_type, score)])

# Assign
names(best_type) <- levels(seurat_int$seurat_clusters)
seurat_int$cell_type <- as.character(best_type[as.character(seurat_int$seurat_clusters)])

# UMAP with cell type
p5 <- DimPlot(seurat_int, group.by="cell_type", label=TRUE, pt.size=0.3, repel=TRUE) +
  ggtitle("Predicted Cell Types")
ggsave(file.path(OUT, "umap_celltype.pdf"), p5, width=10, height=7)

fwrite(cluster_annotations, file.path(OUT, "cluster_annotations.csv"))
cat("  Annotations saved\n")

# ================================================================
# 7. Consensus gene expression
# ================================================================
cat("\n=== Consensus gene expression ===\n")

# Load 12 consensus genes
genes_df <- read.csv("output/stage3/ml_consensus_genes.csv", stringsAsFactors=FALSE)
consensus_genes <- genes_df$Gene
consensus_genes <- consensus_genes[!grepl("^[0-9]", consensus_genes) & !grepl("^LOC", consensus_genes)]

# Check which genes exist in the data
available <- consensus_genes[consensus_genes %in% rownames(seurat_int)]
missing <- consensus_genes[!consensus_genes %in% rownames(seurat_int)]
cat(sprintf("  Available: %d / %d\n", length(available), length(consensus_genes)))
if (length(missing) > 0) cat(sprintf("  Missing: %s\n", paste(missing, collapse=", ")))

# Feature plots for available genes
for (gene in available) {
  p <- FeaturePlot(seurat_int, features=gene, pt.size=0.2, order=TRUE) +
    ggtitle(paste(gene, "- Consensus Gene"))
  ggsave(file.path(OUT, sprintf("feature_%s.pdf", gene)), p, width=7, height=6)
}
cat(sprintf("  Feature plots saved: %d\n", length(available)))

# Dot plot - all available consensus genes
p <- DotPlot(seurat_int, features=available, assay="RNA", group.by="cell_type") +
  RotatedAxis() + ggtitle("12 Consensus Genes Across Cell Types")
ggsave(file.path(OUT, "dotplot_consensus_genes.pdf"), p, width=12, height=5)

# ================================================================
# 8. SPON2 / DHRS3 deep dive
# ================================================================
cat("\n=== SPON2 / DHRS3 deep dive ===\n")

for (gene in c("SPON2", "DHRS3")) {
  if (!gene %in% rownames(seurat_int)) {
    cat(sprintf("  %s not found in data\n", gene))
    next
  }
  
  # VlnPlot by cell type
  p <- VlnPlot(seurat_int, features=gene, group.by="cell_type", pt.size=0) +
    ggtitle(paste(gene, "by Cell Type"))
  ggsave(file.path(OUT, sprintf("vln_%s_celltype.pdf", gene)), p, width=10, height=5)
  
  # VlnPlot by sepsis status
  p <- VlnPlot(seurat_int, features=gene, group.by="sepsis", pt.size=0) +
    ggtitle(paste(gene, "by Sepsis Status"))
  ggsave(file.path(OUT, sprintf("vln_%s_sepsis.pdf", gene)), p, width=6, height=5)
  
  # Differential expression test
  expr_data <- FetchData(seurat_int, vars = c(gene, "sepsis", "cell_type"))
  
  # Wilcoxon rank-sum: Sepsis vs Control
  wt <- wilcox.test(
    as.formula(paste0("`", gene, "` ~ sepsis")),
    data = expr_data[expr_data$sepsis %in% c("Sepsis", "Control"), ]
  )
  
  cat(sprintf("  %s: Sepsis vs Control, Wilcoxon p = %.6f\n", gene, wt$p.value))
  
  # By cell type (only well-represented types)
  cell_types <- names(table(expr_data$cell_type)[table(expr_data$cell_type) > 50])
  for (ct in cell_types) {
    sub <- expr_data[expr_data$cell_type == ct & expr_data$sepsis %in% c("Sepsis", "Control"), ]
    if (length(unique(sub$sepsis)) < 2 || nrow(sub) < 20) next
    
    wt <- wilcox.test(
      as.formula(paste0("`", gene, "` ~ sepsis")),
      data = sub
    )
    if (wt$p.value < 0.05) {
      mean_sepsis <- mean(sub[sub$sepsis == "Sepsis", gene], na.rm=TRUE)
      mean_control <- mean(sub[sub$sepsis == "Control", gene], na.rm=TRUE)
      log2FC <- log2((mean_sepsis + 0.01) / (mean_control + 0.01))
      cat(sprintf("    %s in %s: Sepsis=%.4f, Control=%.4f, log2FC=%.3f, p=%.4f\n",
                  gene, ct, mean_sepsis, mean_control, log2FC, wt$p.value))
    }
  }
}

# ================================================================
# 9. Cell type proportions comparison
# ================================================================
cat("\n=== Cell type proportions: Sepsis vs Control ===\n")

# Count cells per sample per cell type
prop_data <- seurat_int@meta.data %>%
  group_by(sample, sepsis, cell_type) %>%
  summarise(count = n(), .groups="drop") %>%
  group_by(sample) %>%
  mutate(prop = count / sum(count) * 100)

fwrite(prop_data, file.path(OUT, "celltype_proportions.csv"))

# Bar plot: stack proportions by sepsis
p <- prop_data %>%
  ggplot(aes(x=sample, y=prop, fill=cell_type)) +
  geom_bar(stat="identity") +
  theme_minimal() +
  theme(axis.text.x=element_text(angle=45, hjust=1)) +
  labs(title="Cell Type Proportions by Sample", y="Percentage (%)", x="")
ggsave(file.path(OUT, "prop_by_sample.pdf"), p, width=10, height=6)

# Compare: sepsis vs control for each cell type
p <- prop_data %>%
  group_by(sepsis, cell_type) %>%
  summarise(mean_prop = mean(prop), sd_prop = sd(prop), .groups="drop") %>%
  ggplot(aes(x=cell_type, y=mean_prop, fill=sepsis)) +
  geom_bar(stat="identity", position="dodge") +
  geom_errorbar(aes(ymin=mean_prop-sd_prop, ymax=mean_prop+sd_prop),
                position=position_dodge(0.9), width=0.3) +
  theme_minimal() +
  theme(axis.text.x=element_text(angle=45, hjust=1)) +
  labs(title="Cell Type Proportions: Sepsis vs Control", y="Mean %", x="")
ggsave(file.path(OUT, "prop_sepsis_comparison.pdf"), p, width=10, height=6)

# Statistical test per cell type
cat("  Cell type proportion differences (Wilcoxon):\n")
for (ct in unique(prop_data$cell_type)) {
  sub <- prop_data[prop_data$cell_type == ct, ]
  if (length(unique(sub$sepsis)) < 2) next
  wt <- wilcox.test(prop ~ sepsis, data=sub)
  means <- aggregate(prop ~ sepsis, data=sub, mean)
  delta <- diff(means$prop)
  cat(sprintf("  %-20s Sepsis=%.1f%%  Control=%.1f%%  delta=%.1f%%  p=%.4f\n",
              ct, means$prop[means$sepsis=="Sepsis"], means$prop[means$sepsis=="Control"],
              delta, wt$p.value))
}

# ================================================================
# 10. Immune cell type correlation with consensus genes  
# ================================================================
cat("\n=== Immune correlation with consensus genes ===\n")

DefaultAssay(seurat_int) <- "RNA"
cor_results <- data.table()

for (gene in available) {
  for (ct in unique(seurat_int$cell_type)) {
    # Get mean expression of this gene in cells of this type
    cells_ct <- WhichCells(seurat_int, expression = cell_type == ct)
    if (length(cells_ct) < 10) next
    
    expr_ct <- FetchData(seurat_int, vars=gene, cells=cells_ct)[,1]
    mean_expr <- mean(expr_ct)
    
    cor_results <- rbind(cor_results, data.table(
      gene = gene,
      cell_type = ct,
      mean_expr = mean_expr,
      n_cells = length(cells_ct)
    ))
  }
}

fwrite(cor_results, file.path(OUT, "consensus_gene_expression_by_celltype.csv"))
cat("  Expression by cell type saved\n")

# Heatmap
p <- cor_results %>%
  ggplot(aes(x=gene, y=cell_type, fill=log2(mean_expr + 0.01))) +
  geom_tile() +
  scale_fill_gradient2(low="blue", mid="white", high="red", midpoint=0) +
  theme_minimal() +
  theme(axis.text.x=element_text(angle=45, hjust=1)) +
  labs(title="Consensus Gene Expression by Cell Type", fill="log2(Mean+0.01)")
ggsave(file.path(OUT, "heatmap_consensus_by_celltype.pdf"), p, width=10, height=6)

# ================================================================
# Summary
# ================================================================
cat("\n\n=== STAGE 7 COMPLETE ===\n")
cat("Output:", OUT, "\n")
cat("Files:\n")
for (f in list.files(OUT, pattern="\\.(rds|pdf|csv)$")) {
  sz <- file.info(file.path(OUT, f))$size
  if (is.na(sz) || sz == 0) next
  sz_str <- ifelse(sz > 1e6, sprintf("%.1f MB", sz/1e6),
                  ifelse(sz > 1e3, sprintf("%.1f KB", sz/1e3), sprintf("%d B", sz)))
  cat(sprintf("  %-40s %s\n", f, sz_str))
}
