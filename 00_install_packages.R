# Install required R packages for sepsis immunometabolic project
# Run this script to install all dependencies

options(repos = c(CRAN = "https://cloud.r-project.org"))

# CRAN packages
cran_pkgs <- c(
  "corrplot", "ComplexHeatmap", "ConsensusClusterPlus",
  "remotes", "pheatmap", "RColorBrewer"
)
for (p in cran_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p, quiet = TRUE)
    cat("Installed:", p, "\n")
  } else {
    cat("Already installed:", p, "\n")
  }
}

# Bioconductor packages
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager", quiet = TRUE)

bioc_pkgs <- c("ComplexHeatmap", "ensembldb")
for (p in bioc_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    BiocManager::install(p, update = FALSE, ask = FALSE, quiet = TRUE)
    cat("Installed Bioc:", p, "\n")
  } else {
    cat("Already installed Bioc:", p, "\n")
  }
}

# GitHub packages
if (!requireNamespace("immunedeconv", quietly = TRUE)) {
  remotes::install_github("omnideconv/immunedeconv", quiet = TRUE)
  cat("Installed: immunedeconv\n")
}
if (!requireNamespace("TwoSampleMR", quietly = TRUE)) {
  remotes::install_github("MRCIEU/TwoSampleMR", quiet = TRUE)
  cat("Installed: TwoSampleMR\n")
}
if (!requireNamespace("coloc", quietly = TRUE)) {
  remotes::install_github("chr1swallace/coloc", quiet = TRUE)
  cat("Installed: coloc\n")
}
if (!requireNamespace("MendelianRandomization", quietly = TRUE)) {
  remotes::install_github("cran/MendelianRandomization", quiet = TRUE)
  cat("Installed: MendelianRandomization\n")
}
if (!requireNamespace("nnet", quietly = TRUE)) {
  install.packages("nnet", quiet = TRUE)
}

cat("\n=== Package Installation Complete ===\n")
