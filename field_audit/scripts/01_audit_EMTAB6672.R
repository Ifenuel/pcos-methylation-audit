#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(minfi)
  library(limma)
  library(lme4)
  library(data.table)
  library(dplyr)
})

base_dir <- "field_audit"
dir.create(file.path(base_dir, "results"), showWarnings = FALSE, recursive = TRUE)

cat("=== [E-MTAB-6672] Loading SDRF and raw EPIC IDATs ===\n")
sdrf <- fread(file.path(base_dir, "data/E-MTAB-6672/E-MTAB-6672.sdrf.txt"))
# Deduplicate to one row per sample (SDRF has Cy3 Grn and Cy5 Red rows)
meta <- sdrf[!duplicated(`Source Name`), .(
  sample_id = `Source Name`,
  sex_annot = `Characteristics[sex]`,
  tissue = `Characteristics[organism part]`,
  cell_type = `Characteristics[cell type]`,
  disease_raw = `Factor Value[disease]`
)]
meta[, diagnosis := ifelse(grepl("polycystic", disease_raw, ignore.case = TRUE), "PCOS", "Control")]
meta[, diagnosis := factor(diagnosis, levels = c("Control", "PCOS"))]
meta[, slide := sub("_.*", "", sample_id)]
meta[, array_pos := sub(".*_", "", sample_id)]
meta[, Basename := file.path(base_dir, "data/E-MTAB-6672/idats", sample_id)]

stopifnot(all(file.exists(paste0(meta$Basename, "_Grn.idat"))))
stopifnot(all(file.exists(paste0(meta$Basename, "_Red.idat"))))

# Slide x Diagnosis confounding table
tab_slide <- table(meta$slide, meta$diagnosis)
cat("Slide x Diagnosis table:\n")
print(tab_slide)
ft_slide <- fisher.test(tab_slide)
chi_slide <- suppressWarnings(chisq.test(tab_slide))
cramers_v_slide <- sqrt(as.numeric(chi_slide$statistic) / (sum(tab_slide) * (min(dim(tab_slide)) - 1)))
cat(sprintf("Slide x Diagnosis: Fisher p = %.3e, Cramers V = %.4f\n", ft_slide$p.value, cramers_v_slide))

# Array position x Diagnosis table
tab_pos <- table(meta$array_pos, meta$diagnosis)
ft_pos <- fisher.test(tab_pos, simulate.p.value = TRUE, B = 10000)
cat(sprintf("Position x Diagnosis: Fisher p = %.4f\n", ft_pos$p.value))

# Read IDATs
rg <- read.metharray.exp(targets = as.data.frame(meta), extended = FALSE, force = TRUE)
colnames(rg) <- meta$sample_id

detP <- detectionP(rg)
qc_raw <- preprocessRaw(rg)
qc_m <- getQC(qc_raw)
gm_raw <- mapToGenome(qc_raw)
sex_pred <- getSex(gm_raw)

meta[, mean_detP := colMeans(detP)]
meta[, pct_failed_detP01 := colMeans(detP > 0.01) * 100]
meta[, mMed := qc_m$mMed]
meta[, uMed := qc_m$uMed]
meta[, predicted_sex := sex_pred$predictedSex]
meta[, xMed := sex_pred$xMed]
meta[, yMed := sex_pred$yMed]
meta[, qc_pass := (pct_failed_detP01 < 1.0) & (mMed > 10.0) & (uMed > 10.0) & (predicted_sex == "F")]

# 59-SNP genotype identity check
snp_beta <- getSnpBeta(rg)
snp_cor <- cor(snp_beta, use = "pairwise.complete.obs")
diag(snp_cor) <- NA
meta[, max_other_snp_cor := apply(snp_cor, 1, max, na.rm = TRUE)]

cat("QC pass:", sum(meta$qc_pass), "/", nrow(meta), "\n")
cat("Predicted sex:\n"); print(table(meta$predicted_sex))
cat("Max SNP correlation between distinct samples:", round(max(meta$max_other_snp_cor), 4), "\n")
high_pairs <- which(snp_cor > 0.85 & upper.tri(snp_cor), arr.ind = TRUE)
cat("SNP pairs with r > 0.85:", nrow(high_pairs), "\n")
if (nrow(high_pairs) > 0) {
  hp_df <- data.table(
    sample1 = rownames(snp_cor)[high_pairs[,1]],
    sample2 = colnames(snp_cor)[high_pairs[,2]],
    snp_r = snp_cor[high_pairs]
  )
  print(hp_df)
  fwrite(hp_df, file.path(base_dir, "results/EMTAB6672_high_snp_pairs.csv"))
}
fwrite(meta, file.path(base_dir, "results/qc_EMTAB6672.csv"))

# Noob normalization
mset <- preprocessNoob(rg)
beta_full <- getBeta(mset)
gr <- mapToGenome(ratioConvert(mset))
keep_det <- rowMeans(detP[rownames(gr), ] > 0.01) <= 0.05
gr_filt <- gr[keep_det, ]
chr <- as.character(seqnames(gr_filt))
gr_filt <- gr_filt[!(chr %in% c("chrX", "chrY")), ]
gr_filt <- dropLociWithSnps(gr_filt, snps = c("SBE", "CpG"), maf = 0.01)
beta_ewas <- getBeta(gr_filt)
m_ewas <- getM(gr_filt)
cat("Probes: raw =", nrow(beta_full), " ewas_filtered =", nrow(beta_ewas), "\n")

saveRDS(list(meta = meta, beta_full = beta_full, beta_ewas = beta_ewas),
        file.path(base_dir, "data/E-MTAB-6672_noob.rds"))

# Helper for genomic inflation lambda
calc_lambda <- function(pvals) {
  pvals <- pvals[!is.na(pvals) & pvals > 0]
  median(qchisq(1 - pvals, df = 1)) / qchisq(0.5, df = 1)
}

# 1) Naive EWAS (M-values and Beta-values)
design_naive <- model.matrix(~ diagnosis, data = meta)
fit_naive_m <- eBayes(lmFit(m_ewas, design_naive))
tt_naive_m <- topTable(fit_naive_m, coef = "diagnosisPCOS", number = Inf, sort.by = "none")
tt_naive_m$cpg <- rownames(tt_naive_m)

fit_naive_b <- eBayes(lmFit(beta_ewas, design_naive))
tt_naive_b <- topTable(fit_naive_b, coef = "diagnosisPCOS", number = Inf, sort.by = "none")

# 2) Check fixed-effect slide model rank deficiency
design_slide <- model.matrix(~ diagnosis + slide, data = meta)
rank_slide <- qr(design_slide)$rank
cat(sprintf("Fixed-effect (~ diagnosis + slide) ncol = %d, rank = %d (rank-deficient: %s)\n",
            ncol(design_slide), rank_slide, rank_slide < ncol(design_slide)))

# 3) Random-effect slide model via limma::duplicateCorrelation (block = slide)
cat("Estimating duplicateCorrelation for slide random effect (subset 50,000 probes for speed + full fit)...\n")
set.seed(42)
sub_idx <- sample(seq_len(nrow(m_ewas)), min(50000, nrow(m_ewas)))
dc <- duplicateCorrelation(m_ewas[sub_idx, ], design_naive, block = meta$slide)
cat(sprintf("duplicateCorrelation consensus.correlation (ICC of slide) = %.4f\n", dc$consensus.correlation))
fit_re_m <- eBayes(lmFit(m_ewas, design_naive, block = meta$slide, correlation = dc$consensus.correlation))
tt_re_m <- topTable(fit_re_m, coef = "diagnosisPCOS", number = Inf, sort.by = "none")
tt_re_m$cpg <- rownames(tt_re_m)

# 4) Pure within-diagnosis slide-vs-slide EWAS (quantifying pure technical slide batch effect)
idx_pcos <- which(meta$diagnosis == "PCOS")
des_pcos_slide <- model.matrix(~ slide, data = meta[idx_pcos])
fit_pcos_slide <- eBayes(lmFit(m_ewas[, idx_pcos], des_pcos_slide))
tt_pcos_slide <- topTable(fit_pcos_slide, coef = 2, number = Inf, sort.by = "none")

idx_ctrl <- which(meta$diagnosis == "Control")
des_ctrl_slide <- model.matrix(~ slide, data = meta[idx_ctrl])
fit_ctrl_slide <- eBayes(lmFit(m_ewas[, idx_ctrl], des_ctrl_slide))
tt_ctrl_slide <- topTable(fit_ctrl_slide, coef = 2, number = Inf, sort.by = "none")

# Summary table
audit_6672 <- data.table(
  dataset = "E-MTAB-6672",
  model = c(
    "Naive EWAS (M-values)",
    "Naive EWAS (Beta-values)",
    "Slide fixed-effect (~ diagnosis + slide)",
    "Slide random-effect (limma duplicateCorrelation)",
    "Within-PCOS pure slide effect (2 slides, n=16)",
    "Within-Control pure slide effect (2 slides, n=16)"
  ),
  n_samples = c(32, 32, 32, 32, 16, 16),
  n_probes = nrow(m_ewas),
  dmps_fdr05 = c(
    sum(tt_naive_m$adj.P.Val < 0.05),
    sum(tt_naive_b$adj.P.Val < 0.05),
    NA_integer_,
    sum(tt_re_m$adj.P.Val < 0.05),
    sum(tt_pcos_slide$adj.P.Val < 0.05),
    sum(tt_ctrl_slide$adj.P.Val < 0.05)
  ),
  dmps_nom05 = c(
    sum(tt_naive_m$P.Value < 0.05),
    sum(tt_naive_b$P.Value < 0.05),
    NA_integer_,
    sum(tt_re_m$P.Value < 0.05),
    sum(tt_pcos_slide$P.Value < 0.05),
    sum(tt_ctrl_slide$P.Value < 0.05)
  ),
  min_fdr = c(
    min(tt_naive_m$adj.P.Val),
    min(tt_naive_b$adj.P.Val),
    NA_real_,
    min(tt_re_m$adj.P.Val),
    min(tt_pcos_slide$adj.P.Val),
    min(tt_ctrl_slide$adj.P.Val)
  ),
  lambda = c(
    calc_lambda(tt_naive_m$P.Value),
    calc_lambda(tt_naive_b$P.Value),
    NA_real_,
    calc_lambda(tt_re_m$P.Value),
    calc_lambda(tt_pcos_slide$P.Value),
    calc_lambda(tt_ctrl_slide$P.Value)
  ),
  note = c(
    "Unadjusted; completely confounded with BeadChip slide",
    "Unadjusted; completely confounded with BeadChip slide",
    "Inestimable (rank-deficient; Cramers V = 1.000, 0 df for diagnosis)",
    sprintf("Slide ICC = %.4f (note: only 2 slides per group)", dc$consensus.correlation),
    "Pure technical difference between the two all-PCOS slides",
    "Pure technical difference between the two all-Control slides"
  )
)

print(audit_6672)
fwrite(audit_6672, file.path(base_dir, "results/ewas_audit_EMTAB6672.csv"))

# Save full probe-level stats for signature replication & cross-cohort correlation
res_6672 <- data.table(
  cpg = rownames(m_ewas),
  delta_beta_naive = tt_naive_b$logFC,
  t_naive_m = tt_naive_m$t,
  p_naive_m = tt_naive_m$P.Value,
  fdr_naive_m = tt_naive_m$adj.P.Val,
  t_re_m = tt_re_m$t,
  p_re_m = tt_re_m$P.Value,
  fdr_re_m = tt_re_m$adj.P.Val
)
saveRDS(res_6672, file.path(base_dir, "results/ewas_full_EMTAB6672.rds"))
cat("=== E-MTAB-6672 audit complete ===\n")
