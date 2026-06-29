# Stage 5: MR — eQTLGen (exposure, cis-eQTL) → Sepsis GWAS (outcome, ieu-b-4980)
# Uses ieugwasr::associations() directly — no TwoSampleMR needed
PROJECT <- "H:/data/.openclaw/workspace/sepsis_project"
setwd(PROJECT)

Sys.setenv(OPENGWAS_JWT = "eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiJoa2VyMDcyOUAxMjYuY29tIiwiaWF0IjoxNzgyMjg2OTA4LCJleHAiOjE3ODM0OTY1MDh9.S1mMiIMZ0SChI77fmOqjEMbQFTS9UxKe01lczxgE2vBQD7Fr1WfQJ3CkrM28RUSXi7IACn_Rx7DZvOqymUjWIG7wA2g-iOGYYLAnSGZd4-dkd8Tr-7ebq90Oa1F73fqfKyrhs85e_RY_5ZN0OTiGVVRZnkt18HODaBoTVygmNbMn-kCva7BbIyHsNRagCnucNeuWF901-faaEjMbLFvo46mBbkHyRi8yZ51auMhZJDc4SoQwICLUZaKnvEMV9ejxD3GYjM7awsANB-R-mpKuTf7F_gUGPjTb7Yaqm6bVEGFWbqBozlKKe_OzwaqNPf3nT563S8weuGloKF16FaXLFA")

suppressPackageStartupMessages(library(ieugwasr))
library(data.table)
library(ggplot2)

# Helper
"%||%" <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else if (is.character(a) && nchar(a) == 0) b else a

source("scripts/utils_mr_functions.R")

OUT <- "output/05_mr"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

cat("==========================================================\n")
cat("STAGE 5: MENDELIAN RANDOMIZATION\n")
cat("Exposure: eQTLGen cis-eQTL instruments\n")
cat("Outcome: UK Biobank Sepsis (ieu-b-4980, 11,643 cases / 474,841 controls)\n")
cat(Sys.time(), "\n")
cat("==========================================================\n\n")

# ================================================================
# 0. Gene → Ensembl ID mapping
# ================================================================
gene_ensembl <- list(
  SPON2 = "ENSG00000159674", DHRS3 = "ENSG00000162496",
  HDC = "ENSG00000140287", KLRB1 = "ENSG00000111796",
  KLRF1 = "ENSG00000150045", MAP3K7CL = "ENSG00000156265",
  MATK = "ENSG00000007264", PRKACB = "ENSG00000142875",
  SIGLEC17P = "ENSG00000171101", TRDC = "ENSG00000211829"
)
genes <- names(gene_ensembl)
cat("Genes:", paste(genes, collapse = ", "), "\n\n")

# ================================================================
# 1. Extract eQTL instruments from eQTLGen
# ================================================================
cat("=== Step 1: Extract eQTL instruments ===\n")

all_eqtl <- list()
all_snps <- c()

for (gene in genes) {
  ens <- gene_ensembl[[gene]]
  id <- paste0("eqtl-a-", ens)
  cat(sprintf("  %-12s (%s): ", gene, id))
  flush.console()
  
  # Extract top instrument variants via tophits
  assoc <- tryCatch(
    tophits(id, pval = 5e-8, clump = 1, r2 = 0.001, kb = 10000, pop = "EUR"),
    error = function(e) {
      tryCatch(tophits(id, pval = 1e-5, clump = 1, r2 = 0.001, kb = 10000, pop = "EUR"),
        error = function(e2) data.frame())
    }
  )
  
  if (is.null(assoc) || nrow(assoc) == 0) {
    cat("no cis-eQTL instruments\n")
    next
  }
  
  # Normalize column names (tophits uses ea/nea/p; associations uses effect_allele/other_allele/pval)
  if ("ea" %in% names(assoc) && !"effect_allele" %in% names(assoc)) {
    assoc$effect_allele <- assoc$ea
    assoc$other_allele <- assoc$nea
  }
  if ("p" %in% names(assoc) && !"pval" %in% names(assoc)) {
    assoc$pval <- assoc$p
  }
  
  assoc$Gene <- gene
  all_eqtl[[gene]] <- assoc
  all_snps <- c(all_snps, assoc$rsid)
  
  # Print strongest SNP
  tops <- assoc[which.min(assoc$pval), ]
  if (nrow(tops) > 0) {
    cat(sprintf("%d IVs | top: %s (beta=%.4f, p=%.2e)\n",
        nrow(assoc), tops$rsid[1], tops$beta[1], tops$pval[1]))
  }
}

all_snps <- unique(all_snps[!is.na(all_snps)])
cat(sprintf("\nTotal unique eQTL instruments: %d\n", length(all_snps)))
saveRDS(all_eqtl, file.path(OUT, "eqtl_instruments.rds"))

# ================================================================
# 2. Extract outcome data from sepsis GWAS
# ================================================================
cat("\n=== Step 2: Extract sepsis GWAS outcome (ieu-b-4980) ===\n")

if (length(all_snps) > 0) {
  outcome <- tryCatch(
    associations(variants = all_snps, id = "ieu-b-4980"),
    error = function(e) NULL
  )
  
  if (!is.null(outcome) && nrow(outcome) > 0) {
    cat(sprintf("Matched SNPs in sepsis GWAS: %d / %d\n", nrow(outcome), length(all_snps)))
    write.csv(outcome, file.path(OUT, "sepsis_outcome.csv"), row.names = FALSE)
  } else {
    cat("Live API query returned no results. Trying cached data...\n")
    cached <- file.path(OUT, "sepsis_outcome.csv")
    if (file.exists(cached)) {
      outcome <- read.csv(cached, stringsAsFactors = FALSE)
      cat(sprintf("  Loaded %d SNPs from cache\n", nrow(outcome)))
      # Normalize column names (associations returns ea/nea/p; cached from earlier run)
      if ("ea" %in% names(outcome) && !"effect_allele" %in% names(outcome)) {
        outcome$effect_allele <- outcome$ea
        outcome$other_allele <- outcome$nea
      }
      if ("p" %in% names(outcome) && !"pval" %in% names(outcome)) {
        outcome$pval <- outcome$p
      }
    } else {
      cat("No cached data available.\n")
      outcome <- NULL
    }
  }
} else {
  cat("No eQTL instruments to query.\n")
  outcome <- NULL
}

# ================================================================
# 3. Harmonize & Run MR
# ================================================================
cat("\n=== Step 3: Mendelian Randomization ===\n")

if (length(all_eqtl) > 0 && !is.null(outcome) && nrow(outcome) > 0) {
  mr_results <- data.frame()
  single_results <- data.frame()
  
  for (gene in names(all_eqtl)) {
    eqtl <- all_eqtl[[gene]]
    cat(sprintf("\n  %s:\n", gene))
    
    # Harmonize
    harm <- data.frame()
    
    for (i in 1:nrow(eqtl)) {
      e <- eqtl[i, ]
      # Find matching outcome SNP
      o <- outcome[outcome$rsid == e$rsid, ]
      if (nrow(o) == 0) next
      o <- o[1, ]
      
      # Check alleles — skip if any allele info is missing
      ea_e <- toupper(e$effect_allele %||% "")
      oa_e <- toupper(e$other_allele %||% "")
      ea_o <- toupper(o$effect_allele %||% "")
      oa_o <- toupper(o$other_allele %||% "")
      
      if (ea_e == "" || oa_e == "" || ea_o == "" || oa_o == "") {
        cat(sprintf("    ⚠ %s: missing allele info, skip\n", e$rsid))
        next
      }
      
      if (ea_e == ea_o && oa_e == oa_o) {
        dir <- 1
      } else if (ea_e == oa_o && oa_e == ea_o) {
        dir <- -1
      } else {
        cat(sprintf("    ⚠ %s: ambiguous alleles (%s/%s vs %s/%s), skip\n",
            e$rsid, ea_e, oa_e, ea_o, oa_o))
        next
      }
      
      harm <- rbind(harm, data.frame(
        SNP = e$rsid, chr = e$chr, pos = e$position,
        beta_exp = e$beta * dir, se_exp = e$se,
        beta_out = o$beta * dir, se_out = o$se,
        pval_exp = e$pval, pval_out = o$pval,
        eaf_exp = e$eaf, eaf_out = o$eaf,
        stringsAsFactors = FALSE
      ))
    }
    
    if (nrow(harm) < 2) {
      cat(sprintf("    %d IV(s), skipping (need >=2)\n", nrow(harm)))
      next
    }
    
    cat(sprintf("    %d harmonized IVs\n", nrow(harm)))
    
    # Run MR
    res <- run_mr(harm$beta_exp, harm$se_exp, harm$beta_out, harm$se_out, harm$SNP)
    res$Gene <- gene
    res$nSNP <- nrow(harm)
    mr_results <- rbind(mr_results, res, fill = TRUE)
    
    # Single SNP results
    for (i in 1:nrow(harm)) {
      single_results <- rbind(single_results, data.frame(
        Gene = gene, SNP = harm$SNP[i],
        beta = harm$beta_out[i] / harm$beta_exp[i],
        se = abs(harm$se_out[i] / harm$beta_exp[i]),
        beta_exp = harm$beta_exp[i],
        beta_out = harm$beta_out[i],
        stringsAsFactors = FALSE
      ))
    }
    
    # Print IVW
    ivw_row <- res[res$method == "IVW", ]
    if (nrow(ivw_row) > 0) {
      cat(sprintf("    IVW: OR=%.3f [%.3f-%.3f], p=%.4f\n",
          exp(ivw_row$b[1]), exp(ivw_row$b[1] - 1.96 * ivw_row$se[1]),
          exp(ivw_row$b[1] + 1.96 * ivw_row$se[1]), ivw_row$pval[1]))
    }
  }
  
  # Save
  if (nrow(mr_results) > 0) {
    write.csv(mr_results, file.path(OUT, "mr_results.csv"), row.names = FALSE)
    write.csv(single_results, file.path(OUT, "mr_single_snp.csv"), row.names = FALSE)
    
    cat("\n  Generating plots...\n")
    plot_mr_results(mr_results, single_results, OUT)
    
    cat(sprintf("  Results saved to %s\n", file.path(OUT, "mr_results.csv")))
  } else {
    cat("\n  No MR results generated.\n")
  }
}

# ================================================================
# 4. Summary
# ================================================================
cat("\n\n=== STAGE 5 COMPLETE ===\n")
if (file.exists(file.path(OUT, "mr_results.csv"))) {
  res <- read.csv(file.path(OUT, "mr_results.csv"), stringsAsFactors = FALSE)
  cat(sprintf("Genes analyzed: %d\n", length(unique(res$Gene))))
  ivw <- res[res$method == "IVW", ]
  cat(sprintf("IVW significant (p<0.05): %d / %d\n", 
      sum(ivw$pval < 0.05), nrow(ivw)))
  cat("\nIVW Results:\n")
  cat(sprintf("%-12s %5s %8s %8s %8s %8s\n", "Gene", "nSNP", "OR", "CI_low", "CI_high", "Pval"))
  for (i in 1:nrow(ivw)) {
    cat(sprintf("%-12s %5d %8.3f %8.3f %8.3f %8.4f\n",
        ivw$Gene[i], ivw$nSNP[i], exp(ivw$b[i]), 
        exp(ivw$b[i] - 1.96 * ivw$se[i]),
        exp(ivw$b[i] + 1.96 * ivw$se[i]), ivw$pval[i]))
  }
}
cat("\nOutput:", file.path(normalizePath(OUT), "mr_results.csv"), "\n")
cat(Sys.time(), "\n")
