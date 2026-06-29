# Generate MR plots from saved results
library(ggplot2)
library(ggrepel)

OUT <- "H:/data/.openclaw/workspace/sepsis_project/output/05_mr"

mr_results <- read.csv(file.path(OUT, "mr_results.csv"), stringsAsFactors = FALSE)
single_results <- read.csv(file.path(OUT, "mr_single_snp.csv"), stringsAsFactors = FALSE)

# Remove the spurious TRUE row
mr_results <- mr_results[mr_results$method != "TRUE", ]

cat("Genes with MR results:", paste(unique(mr_results$Gene), collapse=", "), "\n")

# ====================================================================
# 1. Forest plot
# ====================================================================
ivw <- mr_results[mr_results$method == "IVW", ]
ivw <- ivw[order(ivw$OR), ]
ivw$Gene <- factor(ivw$Gene, levels = ivw$Gene)

p_forest <- ggplot(ivw, aes(x = OR, y = Gene)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey60", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = OR_lower, xmax = OR_upper), 
                 height = 0.2, color = "#2166AC", linewidth = 0.8) +
  geom_point(aes(color = pval < 0.05), size = 3.5) +
  scale_color_manual(values = c("grey50", "#B2182B"),
                     labels = c("p ≥ 0.05", "p < 0.05"),
                     name = "") +
  scale_x_log10(breaks = c(0.7, 0.8, 0.9, 1.0, 1.1, 1.2)) +
  coord_cartesian(xlim = c(0.7, 1.25)) +
  labs(title = "MR: eQTL → Sepsis Risk (IVW)",
       subtitle = "eQTLGen cis-eQTL → UK Biobank Sepsis (ieu-b-4980)",
       x = "OR (95% CI) per SD increase in gene expression",
       y = "") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        panel.grid.minor = element_blank())

ggsave(file.path(OUT, "mr_forest.pdf"), p_forest, width = 8, height = 5)
ggsave(file.path(OUT, "mr_forest.png"), p_forest, width = 8, height = 5, dpi = 300)
cat("1/5 Forest plot saved\n")

# ====================================================================
# 2. Heatmap of methods concordance
# ====================================================================
methods_to_show <- c("IVW", "Weighted_median", "MR-Egger")
res_wide <- mr_results[mr_results$method %in% methods_to_show, 
                        c("Gene", "method", "pval")]
res_wide$Sig <- cut(res_wide$pval, 
                     breaks = c(0, 0.05, 0.1, 1),
                     labels = c("p < 0.05", "p < 0.1", "NS"),
                     include.lowest = TRUE)

p_heat <- ggplot(res_wide, aes(x = method, y = Gene, fill = Sig)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.4f", pval)), size = 3, color = "grey30") +
  scale_fill_manual(values = c("p < 0.05" = "#B2182B", 
                                "p < 0.1" = "#FDDBC7", 
                                "NS" = "#F5F5F5")) +
  labs(title = "MR Sensitivity: Methods Concordance",
       x = "", y = "", fill = "") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank(),
        legend.position = "bottom")

ggsave(file.path(OUT, "mr_concordance.pdf"), p_heat, width = 6, height = 4)
ggsave(file.path(OUT, "mr_concordance.png"), p_heat, width = 6, height = 4, dpi = 300)
cat("2/5 Concordance heatmap saved\n")

# ====================================================================
# 3. Single SNP MR scatter for each gene
# ====================================================================
if (nrow(single_results) > 0) {
  for (g in unique(single_results$Gene)) {
    sub <- single_results[single_results$Gene == g, ]
    if (nrow(sub) < 3) next
    
    # Find IVW result
    g_ivw <- ivw[ivw$Gene == g, ]
    
    p_scatter <- ggplot(sub, aes(x = beta, y = 1/se, label = SNP)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
      geom_point(size = 2.5, color = "#2166AC", alpha = 0.8) +
      geom_text_repel(size = 3, max.overlaps = 15, segment.color = "grey70") +
      labs(title = paste0(g, ": Single SNP MR (Wald Ratio)"),
           subtitle = ifelse(nrow(g_ivw) > 0, 
                    sprintf("IVW: OR=%.3f [%.3f-%.3f], p=%.4f",
                            g_ivw$OR[1], g_ivw$OR_lower[1], 
                            g_ivw$OR_upper[1], g_ivw$pval[1]), ""),
           x = "log(OR) per SD expression", 
           y = "Precision (1/SE)") +
      theme_minimal(base_size = 11)
    
    ggsave(file.path(OUT, paste0(g, "_mr_single.pdf")), p_scatter, width = 6, height = 4)
    cat(sprintf("  %s scatter saved\n", g))
  }
}
cat("3/5 Single SNP scatter plots saved\n")

# ====================================================================
# 4. Funnel plot
# ====================================================================
if (nrow(single_results) >= 5) {
  p_funnel <- ggplot(single_results, aes(x = beta, y = 1/se)) +
    geom_point(aes(color = Gene), alpha = 0.7, size = 2.5) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    labs(title = "MR Funnel Plot (All SNPs)",
         x = "log(OR)", y = "1/SE") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "right")
  
  ggsave(file.path(OUT, "mr_funnel.pdf"), p_funnel, width = 7, height = 5)
  ggsave(file.path(OUT, "mr_funnel.png"), p_funnel, width = 7, height = 5, dpi = 300)
  cat("4/5 Funnel plot saved\n")
}

# ====================================================================
# 5. Summary table
# ====================================================================
ivw_display <- ivw[, c("Gene", "nSNP", "OR", "OR_lower", "OR_upper", "pval")]
ivw_display$OR <- round(ivw_display$OR, 3)
ivw_display$CI <- sprintf("%.3f-%.3f", ivw_display$OR_lower, ivw_display$OR_upper)
ivw_display$pval_fmt <- format(ivw_display$pval, digits = 3, scientific = TRUE)
ivw_display$Sig <- ifelse(ivw_display$pval < 0.05, "***",
                   ifelse(ivw_display$pval < 0.1, "*", ""))

write.csv(ivw_display[, c("Gene", "nSNP", "OR", "CI", "pval_fmt", "Sig")],
          file.path(OUT, "mr_summary_table.csv"), row.names = FALSE)

cat("\n=== Summary Table ===\n")
for (i in 1:nrow(ivw_display)) {
  cat(sprintf("  %-12s %d\tOR=%.3f [%s]\tp=%s\t%s\n",
      ivw_display$Gene[i], ivw_display$nSNP[i], ivw_display$OR[i],
      ivw_display$CI[i], ivw_display$pval_fmt[i], ivw_display$Sig[i]))
}

cat("\n5/5 Summary table saved\n")
cat("\nOutput directory:", normalizePath(OUT), "\n")
