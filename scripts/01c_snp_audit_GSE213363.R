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

meta213 <- fread("results/qc_GSE213363.csv")
meta213$Basename <- file.path("data/GSE213363/idats", meta213$idat_basename)

# Read SNP probes in 4 memory-safe chunks
n <- nrow(meta213)
chunk_size <- 28
snp_list <- vector("list", ceiling(n / chunk_size))
for (k in seq_len(ceiling(n / chunk_size))) {
  idx <- ((k - 1) * chunk_size + 1):min(k * chunk_size, n)
  rg <- read.metharray.exp(targets = as.data.frame(meta213[idx, ]), extended = FALSE, force = TRUE)
  colnames(rg) <- meta213$gsm[idx]
  snp_list[[k]] <- getSnpBeta(rg)
  rm(rg); gc()
}
snp_mat <- do.call(cbind, snp_list)
cor_mat <- cor(snp_mat, use = "pairwise.complete.obs")
diag(cor_mat) <- NA

# 1. Every pair (i < j) with r > 0.80
high_idx <- which(cor_mat > 0.80 & upper.tri(cor_mat), arr.ind = TRUE)
high_pairs <- data.frame(
  gsm1 = rownames(cor_mat)[high_idx[, 1]],
  gsm2 = colnames(cor_mat)[high_idx[, 2]],
  r    = cor_mat[high_idx]
) %>%
  left_join(meta213 %>% select(gsm1 = gsm, sub1 = subject_id, tp1 = timepoint, arm1 = arm, slide1 = sentrix_id, pos1 = sentrix_pos), by = "gsm1") %>%
  left_join(meta213 %>% select(gsm2 = gsm, sub2 = subject_id, tp2 = timepoint, arm2 = arm, slide2 = sentrix_id, pos2 = sentrix_pos), by = "gsm2") %>%
  mutate(same_labelled_subject = (sub1 == sub2)) %>%
  arrange(same_labelled_subject, desc(r))

fwrite(high_pairs, "results/snp_all_high_cor_pairs_GSE213363.csv")

cat("=== CROSS-SUBJECT HIGH SNP CORRELATIONS (r > 0.80, sub1 != sub2) ===\n")
print(high_pairs %>% filter(!same_labelled_subject))

# 2. Best match for EVERY sample in the 7 flagged subjects (S10, S11, S22, S18, S28, S31, S35)
flagged <- c("S10", "S11", "S22", "S18", "S28", "S31", "S35")
flag_gsms <- meta213$gsm[meta213$subject_id %in% flagged]
detail_rows <- lapply(flag_gsms, function(g) {
  v <- cor_mat[g, ]
  ord <- order(v, decreasing = TRUE, na.last = TRUE)
  top3 <- names(v)[ord[1:3]]
  m0 <- meta213[meta213$gsm == g, ]
  data.frame(
    gsm = g, subject = m0$subject_id, tp = m0$timepoint, arm = m0$arm,
    slide = m0$sentrix_id, pos = m0$sentrix_pos,
    match1_gsm = top3[1], match1_sub = meta213$subject_id[match(top3[1], meta213$gsm)],
    match1_tp = meta213$timepoint[match(top3[1], meta213$gsm)],
    match1_arm = meta213$arm[match(top3[1], meta213$gsm)],
    match1_r = round(v[top3[1]], 4),
    match2_gsm = top3[2], match2_sub = meta213$subject_id[match(top3[2], meta213$gsm)],
    match2_r = round(v[top3[2]], 4)
  )
})
detail_df <- bind_rows(detail_rows)
fwrite(detail_df, "results/snp_flagged_samples_detail_GSE213363.csv")
cat("\n=== DETAILED BEST MATCHES FOR ALL 14 SAMPLES IN 7 FLAGGED SUBJECTS ===\n")
print(detail_df)
