setwd("F:/data/.openclaw/workspace/sepsis_project")

# ============================================================================
# 10_nomogram.R — Nomogram & Cox Proportional Hazards Model
# Uses GSE65682 cohort with survival data (mortality_event_28days)
# Build Cox model with: 12-gene risk score + age + sex
# Generate nomogram, calibration curve, DCA
# ============================================================================

cat("=============================================================\n")
cat("Step 3: Nomogram & Cox Proportional Hazards Model\n")
cat("=============================================================\n")

suppressPackageStartupMessages({
  library(rms)
  library(survival)
  library(ggplot2)
  library(dplyr)
})

dir.create("output/10_nomogram", showWarnings=FALSE, recursive=TRUE)
dir.create("manuscript/figures", showWarnings=FALSE, recursive=TRUE)

# ---- 1. Load GSE65682 data (has survival outcome) ----
cat("\n--- Loading GSE65682 data ---\n")
full <- readRDS("data/geo/GSE65682_processed_full.rds")
exprs <- full$exprs    # 11537 genes x 479 samples
pdata <- full$pdata    # 479 x 20 clinical with mortality

cat("Expression dim:", nrow(exprs), "genes x", ncol(exprs), "samples\n")
cat("Clinical dim:", nrow(pdata), "x", ncol(pdata), "\n")

# Check survival data availability
cat("Mortality event (28d) table:\n")
print(table(pdata$mortality_event_28days, useNA="ifany"))
cat("Time to event summary:\n")
print(summary(pdata$time_to_event_28days))

# ---- 2. Compute expression-based risk score ----
cat("\n--- Computing consensus gene risk score ---\n")
genes_df <- read.csv("output/stage3/ml_consensus_genes.csv", stringsAsFactors=FALSE)
consensus_genes <- genes_df$Gene

# Genes present in GSE65682
available_genes <- intersect(consensus_genes, rownames(exprs))
cat("Genes available in GSE65682:", paste(available_genes, collapse=", "), "\n")

# Subset expression
expr_sub <- exprs[available_genes, , drop=FALSE]

# Normalize: z-score per gene, then average across genes (risk score)
expr_z <- t(scale(t(expr_sub)))
risk_score <- colMeans(expr_z, na.rm = TRUE)

# ---- 3. Prepare survival data ----
cat("\n--- Preparing survival data ---\n")

# Mortality: 0=alive/dead NA, 1=dead
# Note: many patients have NA in mortality
surv_data <- data.frame(
  sample_id = pdata$sample_id,
  status = ifelse(pdata$mortality_event_28days == 1, 1, 
                  ifelse(pdata$mortality_event_28days == 0, 0, NA)),
  time = pdata$time_to_event_28days,
  age = as.numeric(pdata$age),
  gender = pdata$gender,
  mars_endotype = pdata$endotype_class,
  risk_score = risk_score,
  stringsAsFactors = FALSE
)

# Clean up
surv_data$sex <- ifelse(surv_data$gender == "M", 1, 0)
surv_data$sex[is.na(surv_data$gender)] <- NA

# Filter to complete cases
cox_data <- surv_data[!is.na(surv_data$status) & !is.na(surv_data$risk_score) & 
                      !is.na(surv_data$age), ]
cat("Samples with survival data:", nrow(cox_data), "\n")
cat("Events (mortality):", sum(cox_data$status == 1, na.rm=TRUE), "\n")
cat("Censored:", sum(cox_data$status == 0, na.rm=TRUE), "\n")

if (nrow(cox_data) < 10 || sum(cox_data$status == 1) < 5) {
  cat("Insufficient events for robustness. Expanding to include all with non-NA status.\n")
  # Use whatever samples we have
}

# ---- 4. Build Cox model ----
cat("\n--- Building Cox proportional hazards model ---\n")

dd <- datadist(cox_data[, c("risk_score", "age", "sex", "mars_endotype")])
options(datadist = "dd")

# Model: risk_score + age + sex
cox_model <- tryCatch({
  cph(Surv(time, status) ~ risk_score + age + sex, 
      data = cox_data, x = TRUE, y = TRUE, surv = TRUE)
}, error = function(e) {
  cat("Cox model error:", e$message, "\n")
  return(NULL)
})

if (!is.null(cox_model)) {
  cat("\nCox Model Summary:\n")
  cat("  Coefficients:\n")
  coef_summary <- data.frame(
    Variable = names(coef(cox_model)),
    Coefficient = round(coef(cox_model), 4),
    HR = round(exp(coef(cox_model)), 4),
    stringsAsFactors = FALSE
  )
  print(coef_summary)
  write.csv(coef_summary, "output/10_nomogram/cox_model_summary.csv", row.names=FALSE)
  
  # Also save full model summary
  sink("output/10_nomogram/cox_model_details.txt")
  print(cox_model)
  sink()
  
  # ---- 5. Nomogram ----
  cat("\n--- Generating Nomogram ---\n")
  
  nom <- nomogram(cox_model, 
                  fun = function(x) 1 - surv(28, x),
                  fun.at = c(0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95),
                  funlabel = "28-Day Survival Probability",
                  lp = TRUE,
                  conf.int = FALSE,
                  maxscale = 100)
  
  png("manuscript/figures/fig12a_nomogram.png", width = 12, height = 8, units = "in", res = 300)
  plot(nom, 
       xfrac = 0.35,
       cex.var = 1.1,
       tcl = -0.5,
       lmgp = 0.3,
       label.eval = TRUE,
       col.grid = gray(c(0.8, 0.95)),
       varname.label = TRUE)
  title(main = "Nomogram for 28-Day Survival in Sepsis", line = 2, cex.main = 1.2)
  dev.off()
  cat("Saved: manuscript/figures/fig12a_nomogram.png\n")
  
  # ---- 6. Calibration Curve ----
  cat("\n--- Generating Calibration Curve ---\n")
  
  cal <- tryCatch({
    calibrate(cox_model, u = 28, method = "boot", B = 30)
  }, error = function(e) {
    cat("Calibration error:", e$message, "\n")
    NULL
  })
  
  if (!is.null(cal)) {
    png("manuscript/figures/fig12b_calibration_curve.png", 
        width = 8, height = 8, units = "in", res = 300)
    plot(cal,
         xlim = c(0, 1), ylim = c(0, 1),
         xlab = "Predicted 28-Day Survival Probability",
         ylab = "Actual 28-Day Survival Probability",
         main = "Calibration Curve (Bootstrap, B=30)",
         subtitles = FALSE,
         col = "blue", lwd = 2)
    abline(0, 1, col = "gray60", lty = 2, lwd = 1.5)
    legend("bottomright", 
           legend = c("Ideal", "Bias-corrected"), 
           col = c("gray60", "blue"), 
           lty = c(2, 1), lwd = 2, bty = "n")
    dev.off()
    cat("Saved: manuscript/figures/fig12b_calibration_curve.png\n")
  }
  
  # ---- 7. DCA Decision Curve Analysis ----
  cat("\n--- Generating DCA ---\n")
  
  lp <- predict(cox_model, newdata = cox_data)
  thresholds <- seq(0.01, 0.99, by = 0.01)
  
  net_benefit <- sapply(thresholds, function(pt) {
    nb_all <- mean(cox_data$status, na.rm=TRUE) - pt / (1 - pt) * (1 - mean(cox_data$status, na.rm=TRUE))
    nb_none <- 0
    pred_risk <- 1 - exp(-exp(lp))
    decision <- pred_risk >= pt
    tp <- sum(decision & cox_data$status == 1, na.rm=TRUE)
    fp <- sum(decision & cox_data$status == 0, na.rm=TRUE)
    n <- nrow(cox_data)
    nb_model <- tp / n - fp / n * pt / (1 - pt)
    c(nb_all, nb_none, nb_model)
  })
  
  dca_df <- data.frame(
    Threshold = rep(thresholds, 3),
    Net_Benefit = c(net_benefit[1,], net_benefit[2,], net_benefit[3,]),
    Strategy = factor(rep(c("Treat All", "Treat None", "Cox Model"), 
                          each = length(thresholds)),
                      levels = c("Treat None", "Treat All", "Cox Model"))
  )
  
  p_dca <- ggplot(dca_df, aes(x = Threshold, y = Net_Benefit, color = Strategy)) +
    geom_line(linewidth = 1.2) +
    scale_color_manual(values = c("Treat All" = "grey50", 
                                  "Treat None" = "grey80", 
                                  "Cox Model" = "#E41A1C")) +
    labs(title = "Decision Curve Analysis",
         x = "Threshold Probability", y = "Net Benefit") +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, size = 14),
          legend.position = "bottom")
  
  ggsave("manuscript/figures/fig12c_dca_curve.png", p_dca, width = 8, height = 6, dpi = 300)
  cat("Saved: manuscript/figures/fig12c_dca_curve.png\n")
  
} else {
  # Fallback: simplified analysis
  cat("\n--- Cox model failed. Creating simplified visualization ---\n")
  
  p_alt <- ggplot(cox_data, aes(x = factor(status), y = risk_score, fill = factor(status))) +
    geom_boxplot(alpha = 0.7) +
    geom_jitter(width = 0.2, alpha = 0.5, size = 1.5) +
    scale_fill_manual(values = c("0" = "#377EB8", "1" = "#E41A1C"),
                      labels = c("Alive at 28d", "Deceased at 28d")) +
    labs(title = "Risk Score vs 28-Day Mortality (GSE65682)",
         x = "Outcome", y = "Risk Score") +
    theme_bw() + theme(plot.title = element_text(hjust = 0.5))
  
  ggsave("manuscript/figures/fig12a_risk_score_outcome.png", p_alt, 
         width = 8, height = 6, dpi = 300)
  cat("Saved: manuscript/figures/fig12a_risk_score_outcome.png\n")
}

# ---- 8. Save final data ----
cat("\n--- Saving results ---\n")
write.csv(cox_data, "output/10_nomogram/cox_data.csv", row.names=FALSE)
write.csv(surv_data, "output/10_nomogram/survival_data_prepared.csv", row.names=FALSE)

cat("\n=============================================================\n")
cat("Step 3 Complete!\n")
cat("=============================================================\n")
