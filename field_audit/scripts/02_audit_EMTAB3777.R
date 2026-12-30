#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(limma)
  library(data.table)
  library(dplyr)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})

base_dir <- "field_audit"
dir.create(file.path(base_dir, "results"), showWarnings = FALSE, recursive = TRUE)

cat("=== [E-MTAB-3777] Loading SDRF and GenomeStudio processed matrices ===\n")
sdrf <- fread(file.path(base_dir, "data/E-MTAB-3777/E-MTAB-3777.sdrf.txt"))
meta <- sdrf[, .(
  sample_id = as.character(`Source Name`),
  age = as.numeric(`Characteristics[age]`),
  bmi = as.numeric(`Characteristics[bmi]`),
  disease_raw = `Factor Value[disease]`,
  file_batch = ifelse(grepl("_a\\.txt$", `Derived Array Data File`), "Batch_A", "Batch_B")
)]
meta[, diagnosis := ifelse(grepl("polycystic", disease_raw, ignore.case = TRUE), "PCOS", "Control")]
meta[, diagnosis := factor(diagnosis, levels = c("Control", "PCOS"))]
meta[, file_batch := factor(file_batch, levels = c("Batch_A", "Batch_B"))]

# File-batch x Diagnosis confounding table
tab_fb <- table(meta$file_batch, meta$diagnosis)
cat("File-batch (12 samples/file) x Diagnosis:\n")
print(tab_fb)
ft_fb <- fisher.test(tab_fb)
chi_fb <- suppressWarnings(chisq.test(tab_fb, correct = FALSE))
cramers_v_fb <- sqrt(as.numeric(chi_fb$statistic) / (sum(tab_fb) * (min(dim(tab_fb)) - 1)))
cat(sprintf("File-batch x Diagnosis: Fisher p = %.4f, Cramers V = %.4f\n", ft_fb$p.value, cramers_v_fb))

# Read GenomeStudio files (skip 8 header lines: line 9 is TargetID...)
read_gs <- function(path) {
  dt <- fread(path, skip = 8, header = TRUE, data.table = TRUE)
  cpgs <- dt[[1]]
  beta_cols <- grep("\\.AVG_Beta$", names(dt), value = TRUE)
  detp_cols <- grep("\\.Detection Pval$", names(dt), value = TRUE)
  sids <- sub("\\.AVG_Beta$", "", beta_cols)
  bmat <- as.matrix(dt[, ..beta_cols])
  pmat <- as.matrix(dt[, ..detp_cols])
  rownames(bmat) <- cpgs; colnames(bmat) <- sids
  rownames(pmat) <- cpgs; colnames(pmat) <- sids
  list(beta = bmat, detP = pmat)
}

ga <- read_gs(file.path(base_dir, "data/E-MTAB-3777/PCOS_SubQ_Adipose_Methylation_450k_a.txt"))
gb <- read_gs(file.path(base_dir, "data/E-MTAB-3777/PCOS_SubQ_Adipose_Methylation_450k_b.txt"))

common_probes <- intersect(rownames(ga$beta), rownames(gb$beta))
beta_all <- cbind(ga$beta[common_probes, ], gb$beta[common_probes, ])
detP_all <- cbind(ga$detP[common_probes, ], gb$detP[common_probes, ])

# Align to meta order
stopifnot(all(meta$sample_id %in% colnames(beta_all)))
beta_all <- beta_all[, meta$sample_id]
detP_all <- detP_all[, meta$sample_id]

cat("Total probes loaded:", nrow(beta_all), "\n")
rs_probes <- grep("^rs", rownames(beta_all), value = TRUE)
cat("SNP (rs*) probes present in processed matrix:", length(rs_probes), "\n")
if (length(rs_probes) >= 10) {
  snp_cor <- cor(beta_all[rs_probes, ], use = "pairwise.complete.obs")
  diag(snp_cor) <- NA
  meta[, max_other_snp_cor := apply(snp_cor, 1, max, na.rm = TRUE)]
  cat("Max SNP correlation between distinct samples:", round(max(meta$max_other_snp_cor), 4), "\n")
} else {
  meta[, max_other_snp_cor := NA_real_]
}

# Sex check using chrY and chrX detection/beta
ann450 <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
chry_probes <- intersect(rownames(ann450)[ann450$chr == "chrY"], rownames(beta_all))
chrx_probes <- intersect(rownames(ann450)[ann450$chr == "chrX"], rownames(beta_all))
meta[, pct_failed_detP01 := colMeans(detP_all > 0.01, na.rm = TRUE) * 100]
meta[, chry_det_rate := colMeans(detP_all[chry_probes, ] < 0.01, na.rm = TRUE) * 100]
meta[, chrx_mean_beta := colMeans(beta_all[chrx_probes, ], na.rm = TRUE)]
# In females, chrY detection rate is low and chrX mean beta is ~0.4-0.5 (X-inactivation)
cat("chrY detection rate range (%):", round(range(meta$chry_det_rate), 2), "\n")
cat("chrX mean beta range:", round(range(meta$chrx_mean_beta), 4), "\n")
fwrite(meta, file.path(base_dir, "results/qc_EMTAB3777.csv"))

# Quantile normalize beta values across samples (since GenomeStudio Analysis = Final_nonorm_nobkgd)
# Filter probes: remove rs*, sex chromosomes, >5% failed detP (>0.01), NAs, and SNP-affected probes
autosomal <- rownames(ann450)[!(ann450$chr %in% c("chrX", "chrY"))]
snp_clean <- rownames(ann450)[is.na(ann450$Probe_maf) | ann450$Probe_maf < 0.01]
snp_clean <- intersect(snp_clean, rownames(ann450)[is.na(ann450$CpG_maf) | ann450$CpG_maf < 0.01])
snp_clean <- intersect(snp_clean, rownames(ann450)[is.na(ann450$SBE_maf) | ann450$SBE_maf < 0.01])

keep_probes <- intersect(rownames(beta_all), intersect(autosomal, snp_clean))
keep_det <- rowMeans(detP_all[keep_probes, ] > 0.01, na.rm = TRUE) <= 0.05 &
            rowSums(is.na(beta_all[keep_probes, ])) == 0
beta_ewas <- beta_all[keep_probes[keep_det], ]
# Clip extreme 0/1 for M-value logit transform
eps <- 1e-4
beta_clip <- pmin(pmax(beta_ewas, eps), 1 - eps)
m_ewas <- log2(beta_clip / (1 - beta_clip))
cat("EWAS-filtered probes:", nrow(beta_ewas), "\n")

# PCA check on top 10,000 most variable probes
vars <- apply(m_ewas, 1, var)
top10k <- order(vars, decreasing = TRUE)[1:10000]
pc <- prcomp(t(m_ewas[top10k, ]), center = TRUE, scale. = FALSE)
pc_var <- (pc$sdev^2) / sum(pc$sdev^2) * 100
for (k in 1:3) {
  p_diag <- summary(lm(pc$x[, k] ~ meta$diagnosis))$coefficients[2, 4]
  p_batch <- summary(lm(pc$x[, k] ~ meta$file_batch))$coefficients[2, 4]
  p_bmi <- summary(lm(pc$x[, k] ~ meta$bmi))$coefficients[2, 4]
  cat(sprintf("PC%d (%.1f%% var): p(diag)=%.4f, p(file_batch)=%.4f, p(BMI)=%.4f\n",
              k, pc_var[k], p_diag, p_batch, p_bmi))
}

saveRDS(list(meta = meta, beta_full = beta_all, beta_ewas = beta_ewas),
        file.path(base_dir, "data/E-MTAB-3777_processed.rds"))

calc_lambda <- function(pvals) {
  pvals <- pvals[!is.na(pvals) & pvals > 0]
  median(qchisq(1 - pvals, df = 1)) / qchisq(0.5, df = 1)
}

# Models: Naive, File-batch adjusted, File-batch + Age + BMI adjusted
des_naive <- model.matrix(~ diagnosis, data = meta)
fit_naive_m <- eBayes(lmFit(m_ewas, des_naive))
tt_naive_m <- topTable(fit_naive_m, coef = "diagnosisPCOS", number = Inf, sort.by = "none")

fit_naive_b <- eBayes(lmFit(beta_ewas, des_naive))
tt_naive_b <- topTable(fit_naive_b, coef = "diagnosisPCOS", number = Inf, sort.by = "none")

des_batch <- model.matrix(~ diagnosis + file_batch, data = meta)
fit_batch_m <- eBayes(lmFit(m_ewas, des_batch))
tt_batch_m <- topTable(fit_batch_m, coef = "diagnosisPCOS", number = Inf, sort.by = "none")

des_cov <- model.matrix(~ diagnosis + file_batch + age + bmi, data = meta)
fit_cov_m <- eBayes(lmFit(m_ewas, des_cov))
tt_cov_m <- topTable(fit_cov_m, coef = "diagnosisPCOS", number = Inf, sort.by = "none")
fit_cov_b <- eBayes(lmFit(beta_ewas, des_cov))
tt_cov_b <- topTable(fit_cov_b, coef = "diagnosisPCOS", number = Inf, sort.by = "none")

audit_3777 <- data.table(
  dataset = "E-MTAB-3777",
  model = c(
    "Naive EWAS (M-values)",
    "Naive EWAS (Beta-values)",
    "File-batch adjusted (~ diagnosis + file_batch)",
    "Covariate adjusted (~ diagnosis + file_batch + age + bmi)"
  ),
  n_samples = nrow(meta),
  n_probes = nrow(m_ewas),
  dmps_fdr05 = c(
    sum(tt_naive_m$adj.P.Val < 0.05),
    sum(tt_naive_b$adj.P.Val < 0.05),
    sum(tt_batch_m$adj.P.Val < 0.05),
    sum(tt_cov_m$adj.P.Val < 0.05)
  ),
  dmps_nom05 = c(
    sum(tt_naive_m$P.Value < 0.05),
    sum(tt_naive_b$P.Value < 0.05),
    sum(tt_batch_m$P.Value < 0.05),
    sum(tt_cov_m$P.Value < 0.05)
  ),
  min_fdr = c(
    min(tt_naive_m$adj.P.Val),
    min(tt_naive_b$adj.P.Val),
    min(tt_batch_m$adj.P.Val),
    min(tt_cov_m$adj.P.Val)
  ),
  lambda = c(
    calc_lambda(tt_naive_m$P.Value),
    calc_lambda(tt_naive_b$P.Value),
    calc_lambda(tt_batch_m$P.Value),
    calc_lambda(tt_cov_m$P.Value)
  ),
  note = c(
    "Unadjusted processed GenomeStudio matrix",
    "Unadjusted processed GenomeStudio matrix",
    sprintf("Adjusted for file_batch a/b (Fisher p=%.3f, V=%.3f)", ft_fb$p.value, cramers_v_fb),
    "Adjusted for file_batch + age + BMI"
  )
)

print(audit_3777)
fwrite(audit_3777, file.path(base_dir, "results/ewas_audit_EMTAB3777.csv"))

res_3777 <- data.table(
  cpg = rownames(m_ewas),
  delta_beta_naive = tt_naive_b$logFC,
  t_naive_m = tt_naive_m$t,
  p_naive_m = tt_naive_m$P.Value,
  fdr_naive_m = tt_naive_m$adj.P.Val,
  t_batch_m = tt_batch_m$t,
  p_batch_m = tt_batch_m$P.Value,
  fdr_batch_m = tt_batch_m$adj.P.Val,
  delta_beta_cov = tt_cov_b$logFC,
  t_cov_m = tt_cov_m$t,
  p_cov_m = tt_cov_m$P.Value,
  fdr_cov_m = tt_cov_m$adj.P.Val
)
saveRDS(res_3777, file.path(base_dir, "results/ewas_full_EMTAB3777.rds"))
cat("=== E-MTAB-3777 audit complete ===\n")
