# Query IEU OpenGWAS — search sepsis datasets & check eQTL availability
library(ieugwasr)
library(data.table)

Sys.setenv(OPENGWAS_JWT = "eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiJoa2VyMDcyOUAxMjYuY29tIiwiaWF0IjoxNzgyMjg2OTA4LCJleHAiOjE3ODM0OTY1MDh9.S1mMiIMZ0SChI77fmOqjEMbQFTS9UxKe01lczxgE2vBQD7Fr1WfQJ3CkrM28RUSXi7IACn_Rx7DZvOqymUjWIG7wA2g-iOGYYLAnSGZd4-dkd8Tr-7ebq90Oa1F73fqfKyrhs85e_RY_5ZN0OTiGVVRZnkt18HODaBoTVygmNbMn-kCva7BbIyHsNRagCnucNeuWF901-faaEjMbLFvo46mBbkHyRi8yZ51auMhZJDc4SoQwICLUZaKnvEMV9ejxD3GYjM7awsANB-R-mpKuTf7F_gUGPjTb7Yaqm6bVEGFWbqBozlKKe_OzwaqNPf3nT563S8weuGloKF16FaXLFA")

cat("=== Search Sepsis GWAS datasets ===\n")

# Try querying specific sepsis-related IDs
sepsis_ids <- c("ieu-b-4980", "ebi-a-GCST90014043", "ebi-a-GCST90018222")

cat("Querying known sepsis study IDs...\n")
info <- gwasinfo(sepsis_ids)
print(data.frame(
  id = info$id,
  trait = info$trait,
  year = info$year,
  sample_size = info$sample_size,
  ncase = info$ncase,
  ncontrol = info$ncontrol,
  population = info$population,
  author = info$author
), row.names = FALSE)

# Also search for sepsis by trait name (if gwasinfo returns all datasets)
# Let's try a broader search
cat("\n=== Searching 'sepsis' across IEU database ===\n")
cat("(Querying wider set of IDs...)\n")

# Additional potential sepsis IDs to check
more_ids <- c(
  "ieu-b-4980", "ieu-b-4981", "ieu-b-4982",
  "ebi-a-GCST90014043", "ebi-a-GCST90014044", 
  "ebi-a-GCST90018222", "ebi-a-GCST90061447",
  "finngen_R9_A14_SEPSIS", "finngen_R8_A14_SEPSIS",
  "ukb-d-J10_SEPSIS", "ukb-a-504", "ukb-b-15970",
  "ebi-a-GCST004914", "ebi-a-GCST004915",
  "ieu-b-5062", "ieu-b-5063"
)

info2 <- gwasinfo(more_ids)
df <- data.frame(
  id = info2$id,
  trait = info2$trait,
  nsnp = info2$nsnp,
  sample_size = info2$sample_size,
  ncase = info2$ncase,
  ncontrol = info2$ncontrol,
  population = info2$population,
  year = info2$year,
  author = info2$author,
  note = info2$note,
  stringsAsFactors = FALSE
)

# Filter to show sepsis-related ones
idx <- grep("sepsis|septic|SEPSIS|Sepsis|mortality|infection|ICU", df$trait, ignore.case = TRUE)
if (length(idx) > 0) {
  cat("\nSepsis-related datasets found:\n")
  print(df[idx, ], row.names = FALSE)
} else {
  cat("\nNo direct sepsis matches in the queried IDs.\nShowing all queried datasets:\n")
  print(df, row.names = FALSE)
}

# Check if eQTL datasets are available
cat("\n=== Checking eQTL datasets ===\n")
eqtl_ids <- c("ieu-b-4879", "ieu-b-4864", "ebi-a-GCST004627", "ebi-a-GCST004628")
info3 <- gwasinfo(eqtl_ids)
if (nrow(info3) > 0) {
  print(data.frame(id = info3$id, trait = info3$trait, nsnp = info3$nsnp, year = info3$year))
}

cat("\n=== Done ===\n")
