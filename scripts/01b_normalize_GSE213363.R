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
})

cat("=== Chunked ssNoob normalization for GSE213363 (4 chunks of 28 samples) ===\n")
meta213 <- fread("results/qc_GSE213363.csv")
pair_df <- fread("results/snp_pair_check_GSE213363.csv")
meta213$Basename <- file.path("data/GSE213363/idats", meta213$idat_basename)

n <- nrow(meta213)
chunk_size <- 28
n_chunks <- ceiling(n / chunk_size)

beta_list <- vector("list", n_chunks)
mask_list <- vector("list", n_chunks)

for (k in seq_len(n_chunks)) {
  idx <- ((k - 1) * chunk_size + 1):min(k * chunk_size, n)
  sub_meta <- as.data.frame(meta213[idx, ])
  cat(sprintf("Chunk %d/%d (samples %d..%d)...\n", k, n_chunks, min(idx), max(idx)))
  rg <- read.metharray.exp(targets = sub_meta, extended = FALSE, force = TRUE)
  colnames(rg) <- sub_meta$gsm
  dp <- detectionP(rg)
  mset <- preprocessNoob(rg, dyeMethod = "single")
  rm(rg); gc()
  b <- getBeta(mset)
  rm(mset); gc()
  fm <- (dp[rownames(b), colnames(b)] > 0.01)
  rm(dp); gc()
  beta_list[[k]] <- b
  mask_list[[k]] <- fm
  cat(sprintf("  Chunk %d done: %d x %d\n", k, nrow(b), ncol(b)))
}

beta213_full <- do.call(cbind, beta_list)
failed_mask  <- do.call(cbind, mask_list)
rm(beta_list, mask_list); gc()

stopifnot(identical(colnames(beta213_full), meta213$gsm))
cat("Assembled GSE213363 beta_full:", paste(dim(beta213_full), collapse=" x "), "\n")

saveRDS(list(meta = meta213, pair_check = pair_df, beta_full = beta213_full, failed_mask = failed_mask),
        "data/processed/GSE213363_noob.rds", compress = FALSE)
cat("=== DONE 01b_normalize_GSE213363.R ===\n")
