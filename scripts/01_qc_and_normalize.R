#!/usr/bin/env Rscript

# Resolve all input and output paths relative to the repository root.
local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  root <- if (length(file_arg) == 1L) {
    file.path(dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)), "..")
  } else {
    getwd()
  }
  root <- normalizePath(root, mustWork = TRUE)
  if (!file.exists(file.path(root, "scripts", "01_qc_and_normalize.R"))) {
    stop("Run with Rscript, or set the working directory to the repository root.")
  }
  setwd(root)
})
suppressPackageStartupMessages({
  library(minfi)
  library(data.table)
  library(dplyr)
})

dir.create("results", showWarnings = FALSE, recursive = TRUE)
dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)

cat("=== [1/2] Processing GSE80468 (450K, 60 samples) ===\n")
meta804 <- fread("data/GSE80468/metadata.csv")
meta804$Basename <- file.path("data/GSE80468/idats", meta804$idat_basename)
stopifnot(all(file.exists(paste0(meta804$Basename, "_Grn.idat.gz"))))

rg804 <- read.metharray.exp(targets = as.data.frame(meta804), extended = FALSE, force = TRUE)
colnames(rg804) <- meta804$gsm

detP804 <- detectionP(rg804)
qc804_raw <- preprocessRaw(rg804)
qc804_metrics <- getQC(qc804_raw)
gm804_raw <- mapToGenome(qc804_raw)
sex804 <- getSex(gm804_raw)

meta804$mean_detP <- colMeans(detP804)
meta804$pct_failed_detP01 <- colMeans(detP804 > 0.01) * 100
meta804$mMed <- qc804_metrics$mMed
meta804$uMed <- qc804_metrics$uMed
meta804$predicted_sex <- sex804$predictedSex
meta804$xMed <- sex804$xMed
meta804$yMed <- sex804$yMed
meta804$qc_pass <- (meta804$pct_failed_detP01 < 1.0) & (meta804$mMed > 10.0) & (meta804$uMed > 10.0) & (meta804$predicted_sex == "F")

# SNP duplicate check in GSE80468
snp804 <- getSnpBeta(rg804)
snp804_cor <- cor(snp804, use = "pairwise.complete.obs")
diag(snp804_cor) <- NA
max_cor804 <- apply(snp804_cor, 1, max, na.rm = TRUE)
meta804$max_other_snp_cor <- max_cor804
cat("GSE80468 QC pass:", sum(meta804$qc_pass), "/", nrow(meta804), "\n")
cat("GSE80468 predicted sex table:\n"); print(table(meta804$predicted_sex))
cat("GSE80468 max SNP cor between distinct samples:", round(max(max_cor804), 4), "\n")
fwrite(meta804, "results/qc_GSE80468.csv")

# Noob normalization
mset804 <- preprocessNoob(rg804)
beta804_full <- getBeta(mset804)
# Mask individual failed detectionP cells (>0.01) as NA in full matrix? Keep copy with NA mask for clocks
detP804_aligned <- detP804[rownames(beta804_full), colnames(beta804_full)]
beta804_masked <- beta804_full
beta804_masked[detP804_aligned > 0.01] <- NA

# EWAS-filtered genomic ratio set
gr804 <- mapToGenome(ratioConvert(mset804))
keep_det804 <- rowMeans(detP804[rownames(gr804), ] > 0.01) <= 0.05
gr804_filt <- gr804[keep_det804, ]
# Drop sex chromosomes
chr804 <- as.character(seqnames(gr804_filt))
gr804_filt <- gr804_filt[!(chr804 %in% c("chrX", "chrY")), ]
# Drop SNP-affected probes (MAF >= 0.01)
gr804_filt <- dropLociWithSnps(gr804_filt, snps = c("SBE", "CpG"), maf = 0.01)
beta804_ewas <- getBeta(gr804_filt)
cat("GSE80468 probes: raw=", nrow(beta804_full), " ewas_filtered=", nrow(beta804_ewas), "\n")

saveRDS(list(meta = meta804, beta_full = beta804_full, beta_masked = beta804_masked, beta_ewas = beta804_ewas),
        "data/processed/GSE80468_noob.rds")
rm(rg804, detP804, detP804_aligned, qc804_raw, gm804_raw, mset804, gr804, gr804_filt, beta804_full, beta804_masked, beta804_ewas)
gc()

cat("\n=== [2/2] Processing GSE213363 (EPIC 850K, 112 samples) ===\n")
meta213 <- fread("data/GSE213363/metadata.csv")
meta213$Basename <- file.path("data/GSE213363/idats", meta213$idat_basename)
stopifnot(all(file.exists(paste0(meta213$Basename, "_Grn.idat.gz"))))

rg213 <- read.metharray.exp(targets = as.data.frame(meta213), extended = FALSE, force = TRUE)
colnames(rg213) <- meta213$gsm

detP213 <- detectionP(rg213)
qc213_raw <- preprocessRaw(rg213)
qc213_metrics <- getQC(qc213_raw)
gm213_raw <- mapToGenome(qc213_raw)
sex213 <- getSex(gm213_raw)

meta213$mean_detP <- colMeans(detP213)
meta213$pct_failed_detP01 <- colMeans(detP213 > 0.01) * 100
meta213$mMed <- qc213_metrics$mMed
meta213$uMed <- qc213_metrics$uMed
meta213$predicted_sex <- sex213$predictedSex
meta213$xMed <- sex213$xMed
meta213$yMed <- sex213$yMed
meta213$qc_pass <- (meta213$pct_failed_detP01 < 1.0) & (meta213$mMed > 10.0) & (meta213$uMed > 10.0) & (meta213$predicted_sex == "F")

# SNP pair verification for every Before/After pair
snp213 <- getSnpBeta(rg213)
snp213_cor <- cor(snp213, use = "pairwise.complete.obs")
diag(snp213_cor) <- NA

subjects <- unique(meta213$subject_id)
pair_rows <- lapply(subjects, function(sid) {
  sub_df <- meta213[meta213$subject_id == sid, ]
  pre_gsm <- sub_df$gsm[sub_df$timepoint == "Pre"]
  post_gsm <- sub_df$gsm[sub_df$timepoint == "Post"]
  if (length(pre_gsm) != 1 || length(post_gsm) != 1) {
    return(data.frame(subject_id = sid, arm = sub_df$arm[1], pre_gsm = paste(pre_gsm, collapse=";"),
                      post_gsm = paste(post_gsm, collapse=";"), within_pair_cor = NA,
                      best_match_for_pre = NA, best_match_cor = NA, max_nonpair_cor = NA, pair_verified = FALSE))
  }
  wcor <- snp213_cor[pre_gsm, post_gsm]
  row_cors <- snp213_cor[pre_gsm, ]
  best_gsm <- names(which.max(row_cors))
  best_cor <- max(row_cors, na.rm = TRUE)
  nonpair_cors <- row_cors[names(row_cors) != post_gsm]
  max_nonpair <- max(nonpair_cors, na.rm = TRUE)
  data.frame(subject_id = sid, arm = sub_df$arm[1], pre_gsm = pre_gsm, post_gsm = post_gsm,
             within_pair_cor = wcor, best_match_for_pre = best_gsm, best_match_cor = best_cor,
             max_nonpair_cor = max_nonpair, pair_verified = (best_gsm == post_gsm) & (wcor > 0.90))
})
pair_df <- bind_rows(pair_rows)
fwrite(pair_df, "results/snp_pair_check_GSE213363.csv")

cat("GSE213363 QC pass:", sum(meta213$qc_pass), "/", nrow(meta213), "\n")
cat("GSE213363 predicted sex table:\n"); print(table(meta213$predicted_sex))
cat("GSE213363 SNP pairs verified:", sum(pair_df$pair_verified), "/", nrow(pair_df), "\n")
cat("  min within-pair SNP cor:", round(min(pair_df$within_pair_cor, na.rm=TRUE), 4),
    "| max non-pair SNP cor:", round(max(pair_df$max_nonpair_cor, na.rm=TRUE), 4), "\n")
if (any(!pair_df$pair_verified)) {
  cat("MISMATCHED PAIRS:\n")
  print(pair_df[!pair_df$pair_verified, ])
}
fwrite(meta213, "results/qc_GSE213363.csv")

# Optional: skip the memory-intensive single-pass normalization and use 01b.
if (Sys.getenv("PCOS_SKIP_GSE213363_NORMALIZATION", "") == "1") {
  cat("GSE213363 QC complete. Continue with scripts/01b_normalize_GSE213363.R.", "\n")
  quit(save = "no", status = 0)
}

# Noob normalization
mset213 <- preprocessNoob(rg213)
beta213_full <- getBeta(mset213)
detP213_aligned <- detP213[rownames(beta213_full), colnames(beta213_full)]
beta213_masked <- beta213_full
beta213_masked[detP213_aligned > 0.01] <- NA

gr213 <- mapToGenome(ratioConvert(mset213))
keep_det213 <- rowMeans(detP213[rownames(gr213), ] > 0.01) <= 0.05
gr213_filt <- gr213[keep_det213, ]
chr213 <- as.character(seqnames(gr213_filt))
gr213_filt <- gr213_filt[!(chr213 %in% c("chrX", "chrY")), ]
gr213_filt <- dropLociWithSnps(gr213_filt, snps = c("SBE", "CpG"), maf = 0.01)
beta213_ewas <- getBeta(gr213_filt)
cat("GSE213363 probes: raw=", nrow(beta213_full), " ewas_filtered=", nrow(beta213_ewas), "\n")

saveRDS(list(meta = meta213, pair_check = pair_df, beta_full = beta213_full, beta_masked = beta213_masked, beta_ewas = beta213_ewas),
        "data/processed/GSE213363_noob.rds")
cat("=== DONE 01_qc_and_normalize.R ===\n")
