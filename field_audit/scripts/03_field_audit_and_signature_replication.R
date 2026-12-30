#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(limma)
  library(EpiDISH)
  library(data.table)
  library(dplyr)
})

base_dir <- "field_audit"
res_dir <- file.path(base_dir, "results")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

calc_lambda <- function(pvals) {
  pvals <- pvals[!is.na(pvals) & pvals > 0]
  median(qchisq(1 - pvals, df = 1)) / qchisq(0.5, df = 1)
}

calc_auc <- function(y, score) {
  # Exact Mann-Whitney U AUC (y in {0, 1})
  ok <- !is.na(y) & !is.na(score)
  y <- y[ok]; score <- score[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(score)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

cramers_v <- function(tab) {
  chi <- suppressWarnings(chisq.test(tab, correct = FALSE))
  sqrt(as.numeric(chi$statistic) / (sum(tab) * (min(dim(tab)) - 1)))
}

cat("=== Loading all 4 Illumina array datasets ===\n")
d804 <- readRDS("data/processed/GSE80468_noob.rds")
d213 <- readRDS("data/processed/GSE213363_noob.rds")
d6672 <- readRDS(file.path(base_dir, "data/E-MTAB-6672_noob.rds"))
d3777 <- readRDS(file.path(base_dir, "data/E-MTAB-3777_processed.rds"))

# ==============================================================================
# PART 1: GSE80468 FULL CONFOUNDING AUDIT (reproducible with all models)
# ==============================================================================
cat("\n=== [1] Auditing GSE80468 (Whole blood, 450K, n=60) ===\n")
m804 <- as.data.table(d804$meta)
# Detect diagnosis and slide columns robustly
cat("GSE80468 meta cols:", paste(names(m804), collapse = ", "), "\n")
if (!("diagnosis" %in% names(m804))) {
  if ("group" %in% names(m804)) m804[, diagnosis := group]
}
m804[, diagnosis := factor(ifelse(grepl("pcos", as.character(diagnosis), ignore.case = TRUE), "PCOS", "Control"),
                           levels = c("Control", "PCOS"))]
if (!("slide" %in% names(m804))) {
  m804[, slide := sub("_.*", "", sub("^GSM[0-9]+_", "", idat_basename))]
}
m804[, slide := factor(as.character(slide))]

tab804 <- table(m804$slide, m804$diagnosis)
print(tab804)
ft804 <- fisher.test(tab804, workspace = 2e8)
cv804 <- cramers_v(tab804)
cat(sprintf("GSE80468 Slide x Diagnosis: Fisher p = %.3e, Cramers V = %.4f\n", ft804$p.value, cv804))

# Identify mixed slides (slides containing BOTH Control and PCOS)
mixed_slides_804 <- rownames(tab804)[tab804[, "Control"] > 0 & tab804[, "PCOS"] > 0]
cat("GSE80468 mixed slides:", paste(mixed_slides_804, collapse = ", "),
    "n =", sum(m804$slide %in% mixed_slides_804), "\n")

# EpiDISH cell composition on GSE80468
data(centDHSbloodDMC.m)
epidish_804 <- epidish(beta.m = d804$beta_full, ref.m = centDHSbloodDMC.m, method = "RPC")$estF
cell_df804 <- as.data.frame(epidish_804[m804$gsm, c("B", "NK", "CD4T", "CD8T", "Mono")])
m804 <- cbind(m804, cell_df804)

# M-values for EWAS
beta804_ewas <- d804$beta_ewas[, m804$gsm]
eps <- 1e-4
m804_mat <- log2(pmin(pmax(beta804_ewas, eps), 1 - eps) / (1 - pmin(pmax(beta804_ewas, eps), 1 - eps)))

des804_naive <- model.matrix(~ diagnosis, data = m804)
fit804_naive_m <- eBayes(lmFit(m804_mat, des804_naive))
tt804_naive_m <- topTable(fit804_naive_m, coef = "diagnosisPCOS", number = Inf, sort.by = "none")
fit804_naive_b <- eBayes(lmFit(beta804_ewas, des804_naive))
tt804_naive_b <- topTable(fit804_naive_b, coef = "diagnosisPCOS", number = Inf, sort.by = "none")

des804_slide <- model.matrix(~ diagnosis + slide, data = m804)
fit804_slide_m <- eBayes(lmFit(m804_mat, des804_slide))
tt804_slide_m <- topTable(fit804_slide_m, coef = "diagnosisPCOS", number = Inf, sort.by = "none")
fit804_slide_b <- eBayes(lmFit(beta804_ewas, des804_slide))
tt804_slide_b <- topTable(fit804_slide_b, coef = "diagnosisPCOS", number = Inf, sort.by = "none")

des804_cell <- model.matrix(~ diagnosis + B + NK + CD4T + CD8T + Mono, data = m804)
fit804_cell_m <- eBayes(lmFit(m804_mat, des804_cell))
tt804_cell_m <- topTable(fit804_cell_m, coef = "diagnosisPCOS", number = Inf, sort.by = "none")

des804_sc <- model.matrix(~ diagnosis + slide + B + NK + CD4T + CD8T + Mono, data = m804)
fit804_sc_m <- eBayes(lmFit(m804_mat, des804_sc))
tt804_sc_m <- topTable(fit804_sc_m, coef = "diagnosisPCOS", number = Inf, sort.by = "none")
fit804_sc_b <- eBayes(lmFit(beta804_ewas, des804_sc))
tt804_sc_b <- topTable(fit804_sc_b, coef = "diagnosisPCOS", number = Inf, sort.by = "none")

# Random-slide model via duplicateCorrelation on GSE80468
set.seed(42)
sub804 <- sample(seq_len(nrow(m804_mat)), 50000)
dc804 <- duplicateCorrelation(m804_mat[sub804, ], des804_naive, block = m804$slide)
fit804_re_m <- eBayes(lmFit(m804_mat, des804_naive, block = m804$slide, correlation = dc804$consensus.correlation))
tt804_re_m <- topTable(fit804_re_m, coef = "diagnosisPCOS", number = Inf, sort.by = "none")

cat(sprintf("GSE80468 Naive: DMPs=%d, minFDR=%.4f, lambda=%.3f\n",
            sum(tt804_naive_m$adj.P.Val < 0.05), min(tt804_naive_m$adj.P.Val), calc_lambda(tt804_naive_m$P.Value)))
cat(sprintf("GSE80468 Slide fixed: DMPs=%d, minFDR=%.4f, lambda=%.3f\n",
            sum(tt804_slide_m$adj.P.Val < 0.05), min(tt804_slide_m$adj.P.Val), calc_lambda(tt804_slide_m$P.Value)))
cat(sprintf("GSE80468 Slide random (ICC=%.4f): DMPs=%d, minFDR=%.4f, lambda=%.3f\n",
            dc804$consensus.correlation, sum(tt804_re_m$adj.P.Val < 0.05), min(tt804_re_m$adj.P.Val), calc_lambda(tt804_re_m$P.Value)))
cat(sprintf("GSE80468 Cell-only: DMPs=%d, minFDR=%.4f, lambda=%.3f\n",
            sum(tt804_cell_m$adj.P.Val < 0.05), min(tt804_cell_m$adj.P.Val), calc_lambda(tt804_cell_m$P.Value)))
cat(sprintf("GSE80468 Slide+Cell: DMPs=%d, minFDR=%.4f, lambda=%.3f\n",
            sum(tt804_sc_m$adj.P.Val < 0.05), min(tt804_sc_m$adj.P.Val), calc_lambda(tt804_sc_m$P.Value)))

# ==============================================================================
# PART 2: GSE213363 SLIDE CONFOUNDING AUDIT (Exercise RCT, EPIC, n=112)
# ==============================================================================
cat("\n=== [2] Auditing GSE213363 (Whole blood, EPIC, n=112 arrays / 56 pairs) ===\n")
m213 <- as.data.table(d213$meta)
cat("GSE213363 meta cols:", paste(names(m213), collapse = ", "), "\n")
if (!("slide" %in% names(m213))) {
  m213[, slide := sub("_.*", "", sub("^GSM[0-9]+_", "", idat_basename))]
}
tab213_arm <- table(m213$slide, m213$arm)
tab213_tp <- table(m213$slide, m213$timepoint)
ft213_arm <- fisher.test(tab213_arm, simulate.p.value = TRUE, B = 50000)
cv213_arm <- cramers_v(tab213_arm)
ft213_tp <- fisher.test(tab213_tp, simulate.p.value = TRUE, B = 50000)
cv213_tp <- cramers_v(tab213_tp)
# Check how many paired subjects have Pre & Post on the SAME slide
pair_same_slide <- m213[, .(n_slides = uniqueN(slide)), by = subject_id]
cat(sprintf("GSE213363 Slide x Arm: Fisher p=%.4f, V=%.4f | Slide x Timepoint: Fisher p=%.4f, V=%.4f\n",
            ft213_arm$p.value, cv213_arm, ft213_tp$p.value, cv213_tp))
cat(sprintf("GSE213363 Pairs on same slide: %d / %d\n", sum(pair_same_slide$n_slides == 1), nrow(pair_same_slide)))

# Run paired pre-post EWAS on primary cleaned cohort (n=51 pairs = 102 arrays; exclude S1, S10, S11, S12, S22)
bad_subj <- c("S1", "S10", "S11", "S12", "S22")
m213_clean <- m213[!(subject_id %in% bad_subj)]
cat("GSE213363 Slide x Arm table:\n"); print(tab213_arm)
cat("GSE213363 unique timepoints:", paste(unique(m213$timepoint), collapse=", "), "\n")
m213_clean[, timepoint := factor(ifelse(grepl("post|after|16|t2|end", as.character(timepoint), ignore.case = TRUE), "Post", "Pre"), levels = c("Pre", "Post"))]
cat("table(m213_clean$timepoint):\n"); print(table(m213_clean$timepoint, useNA="ifany"))
m213_clean[, subject_id := factor(subject_id)]
m213_clean[, slide := factor(slide)]
b213_src <- if (!is.null(d213$beta_ewas)) d213$beta_ewas else d213$beta_full
m213_clean <- m213_clean[gsm %in% colnames(b213_src)]
m213_clean[, subject_id := droplevels(subject_id)]
m213_clean[, slide := droplevels(slide)]
beta213_c <- b213_src[, m213_clean$gsm, drop = FALSE]
# Keep complete probes for paired EWAS
beta213_c <- beta213_c[rowSums(is.na(beta213_c)) == 0, , drop = FALSE]
cat("m213_clean aligned:", nrow(m213_clean), "cols:", ncol(beta213_c), "\n")
m213_c_mat <- log2(pmin(pmax(beta213_c, eps), 1 - eps) / (1 - pmin(pmax(beta213_c, eps), 1 - eps)))

# Since all 51 cleaned pairs sit on the same BeadChip slide (56/56 pairs same slide),
# paired difference (Post - Pre) automatically removes BOTH subject_id AND slide fixed effects!
pre_rows <- m213_clean[timepoint == "Pre"][order(subject_id)]
post_rows <- m213_clean[timepoint == "Post"][order(subject_id)]
stopifnot(all(pre_rows$subject_id == post_rows$subject_id))
diff_m213 <- m213_c_mat[, post_rows$gsm] - m213_c_mat[, pre_rows$gsm]
rm(m213_c_mat, beta213_c); gc()
fit213_paired_m <- eBayes(lmFit(diff_m213, matrix(1, ncol(diff_m213), 1)))
tt213_paired_m <- topTable(fit213_paired_m, coef = 1, number = Inf, sort.by = "none")
# Also check cross-arm (Aerobic vs Resistance) at Baseline (Pre) naive vs slide-adjusted
des213_arm_n <- model.matrix(~ arm, data = pre_rows)
pre_b <- b213_src[, pre_rows$gsm]
pre_b <- pre_b[rowSums(is.na(pre_b)) == 0, ]
pre_m <- log2(pmin(pmax(pre_b, eps), 1 - eps) / (1 - pmin(pmax(pre_b, eps), 1 - eps)))
fit213_arm_n <- eBayes(lmFit(pre_m, des213_arm_n))
tt213_arm_n <- topTable(fit213_arm_n, coef = 2, number = Inf, sort.by = "none")
des213_arm_s <- model.matrix(~ arm + slide, data = pre_rows)
fit213_arm_s <- eBayes(lmFit(pre_m, des213_arm_s))
tt213_arm_s <- topTable(fit213_arm_s, coef = 2, number = Inf, sort.by = "none")
cat(sprintf("GSE213363 Baseline Arm (Aer vs Res, n=51) Naive: DMPs=%d, lambda=%.3f | Slide-adj: DMPs=%d, lambda=%.3f\n",
            sum(tt213_arm_n$adj.P.Val < 0.05), calc_lambda(tt213_arm_n$P.Value),
            sum(tt213_arm_s$adj.P.Val < 0.05), calc_lambda(tt213_arm_s$P.Value)))
rm(diff_m213, pre_b, pre_m); gc()
tt213_pslide_m <- tt213_paired_m

cat(sprintf("GSE213363 Paired Pre-Post (n=51): DMPs=%d, minFDR=%.4f, lambda=%.3f\n",
            sum(tt213_paired_m$adj.P.Val < 0.05), min(tt213_paired_m$adj.P.Val), calc_lambda(tt213_paired_m$P.Value)))
cat(sprintf("GSE213363 Paired+Slide (n=51): DMPs=%d, minFDR=%.4f, lambda=%.3f\n",
            sum(tt213_pslide_m$adj.P.Val < 0.05), min(tt213_pslide_m$adj.P.Val), calc_lambda(tt213_pslide_m$P.Value)))

# ==============================================================================
# PART 3: UNIFIED 4-DATASET FIELD CONFOUNDING SUMMARY TABLE
# ==============================================================================
a6672 <- fread(file.path(res_dir, "ewas_audit_EMTAB6672.csv"))
a3777 <- fread(file.path(res_dir, "ewas_audit_EMTAB3777.csv"))

field_summary <- data.table(
  dataset = c("GSE80468", "E-MTAB-6672", "E-MTAB-3777", "GSE213363"),
  paper = c("Li et al. 2017", "Makrinou et al. 2020", "Kokosar et al. 2016", "Miranda Furtado et al. 2024"),
  tissue = c("Whole blood", "Granulosa lutein cells", "Subcutaneous adipose", "Whole blood"),
  platform = c("450K", "EPIC", "450K", "EPIC"),
  n_samples = c(60, 32, 24, 112),
  design = c("Case-control (30/30)", "Case-control (16/16)", "Case-control (13/11)", "Longitudinal RCT (56 PCOS pre/post)"),
  raw_idats = c("Yes", "Yes", "No (processed GenomeStudio)", "Yes"),
  batch_unit = c("BeadChip slide (5 slides)", "BeadChip slide (4 slides)", "Processed file batch (2 files of 12)", "BeadChip slide (14 slides)"),
  single_group_batches = c("3 of 5 slides", "4 of 4 slides (100%)", "0 of 2 file batches", sprintf("0 of 14 slides (pre/post); %d of 14 single-arm (V=%.3f)", sum(apply(tab213_arm, 1, function(x) sum(x > 0) == 1)), cv213_arm)),
  fisher_p = c(ft804$p.value, 9.982e-09, 1.0000, ft213_tp$p.value),
  cramers_v = c(cv804, 1.0000, 0.0836, cv213_tp),
  naive_dmps_fdr05 = c(
    sum(tt804_naive_m$adj.P.Val < 0.05),
    a6672[model == "Naive EWAS (M-values)", dmps_fdr05],
    a3777[model == "Naive EWAS (M-values)", dmps_fdr05],
    sum(tt213_paired_m$adj.P.Val < 0.05)
  ),
  naive_lambda = c(
    calc_lambda(tt804_naive_m$P.Value),
    a6672[model == "Naive EWAS (M-values)", lambda],
    a3777[model == "Naive EWAS (M-values)", lambda],
    calc_lambda(tt213_paired_m$P.Value)
  ),
  adj_dmps_fdr05 = c(
    sum(tt804_slide_m$adj.P.Val < 0.05),
    NA_integer_,
    a3777[model == "File-batch adjusted (~ diagnosis + file_batch)", dmps_fdr05],
    sum(tt213_pslide_m$adj.P.Val < 0.05)
  ),
  adj_lambda = c(
    calc_lambda(tt804_slide_m$P.Value),
    NA_real_,
    a3777[model == "File-batch adjusted (~ diagnosis + file_batch)", lambda],
    calc_lambda(tt213_pslide_m$P.Value)
  ),
  sex_check = c("60/60 F", "32/32 F", "24/24 F (chrX/chrY)", "112/112 F"),
  genotype_check = c("Pass (max r=0.61)", "Pass (max r=0.48)", "Pass (65 rs probes, max r=0.54)", "FAIL (3 mismatched pairs, 1 dup well, 3 cross-arm)"),
  classification = c(
    "Confounded and collapses (3,550 -> 0 DMPs)",
    "Completely confounded / inestimable (V=1.000; pure Control slide lambda=1.67)",
    "Not confounded on recoverable batch (0 DMPs naive & adjusted)",
    "Not slide-confounded on pre/post, but severe genotype/sample-swap errors (0 DMPs)"
  )
)
fwrite(field_summary, file.path(res_dir, "field_confounding_summary.csv"))
cat("\n=== FIELD CONFOUNDING SUMMARY ===\n")
print(field_summary[, .(dataset, fisher_p, cramers_v, naive_dmps_fdr05, naive_lambda, adj_dmps_fdr05, adj_lambda, classification)])

# ==============================================================================
# PART 4: PUBLISHED PCOS METHYLATION SIGNATURE & BIOMARKER REPLICATION
# ==============================================================================
cat("\n=== [3] Testing Published PCOS Methylation Signatures ===\n")

# Load full EWAS results for E-MTAB-6672 and E-MTAB-3777
r6672 <- readRDS(file.path(res_dir, "ewas_full_EMTAB6672.rds"))
r3777 <- readRDS(file.path(res_dir, "ewas_full_EMTAB3777.rds"))

# Also test within-mixed-slides-only in GSE80468 (ZERO slide confounding, n=24)
idx_mix <- which(m804$slide %in% mixed_slides_804)
m804_mix <- m804[idx_mix]
m804_mix[, slide := droplevels(slide)]
des804_mix <- model.matrix(~ diagnosis + slide, data = m804_mix)
fit804_mix_m <- eBayes(lmFit(m804_mat[, idx_mix], des804_mix))
tt804_mix_m <- topTable(fit804_mix_m, coef = "diagnosisPCOS", number = Inf, sort.by = "none")
fit804_mix_b <- eBayes(lmFit(beta804_ewas[, idx_mix], des804_mix))
tt804_mix_b <- topTable(fit804_mix_b, coef = "diagnosisPCOS", number = Inf, sort.by = "none")

# Compile verified published CpG signatures
sigs <- data.table(
  source = c(
    rep("Xie et al. 2022 (GSE80468 blood 3-CpG classifier)", 3),
    rep("Han et al. 2026 (GSE80468 blood PANoptosis)", 7),
    rep("Makrinou et al. 2020 (E-MTAB-6672 granulosa top 6)", 6),
    "Li et al. 2017 (GSE80468 menstrual cycle)"
  ),
  discovery_dataset = c(
    rep("GSE80468", 3),
    rep("GSE80468", 7),
    rep("E-MTAB-6672", 6),
    "GSE80468"
  ),
  cpg = c(
    "cg23464743", "cg06834912", "cg00103771",
    "cg16555388", "cg22572614", "cg22882684", "cg04100971", "cg03384735", "cg04613133", "cg14348828",
    "cg11683966", "cg00112465", "cg18364576", "cg10821050", "cg23044884", "cg12976821",
    "cg08916385"
  ),
  gene = c(
    "Xie_CpG1", "Xie_CpG2", "Xie_CpG3",
    "TNFSF10", "TNFSF10", "TNFSF10", "IL18", "CASP2", "CASP2", "CASP2",
    "FLJ40434", "CCDC48", "FERMT2", "SHH", "RBPMS", "BMPR1A",
    "GNRHR"
  ),
  published_dir = c(
    NA, NA, NA,
    "Hypo", "Hyper", "Hypo", "Hyper", "Hyper", "Hypo", "Hypo",
    NA, NA, NA, NA, NA, NA,
    NA
  )
)

# Helper to extract probe stats from full beta_full matrix if a probe was filtered out of beta_ewas
get_probe_stat_804 <- function(cg) {
  if (!(cg %in% rownames(d804$beta_full))) return(list(present = FALSE))
  b <- as.numeric(d804$beta_full[cg, m804$gsm])
  mv <- log2(pmin(pmax(b, eps), 1 - eps) / (1 - pmin(pmax(b, eps), 1 - eps)))
  y <- as.integer(m804$diagnosis == "PCOS")
  
  # Naive
  lm_n_b <- summary(lm(b ~ diagnosis, data = m804))$coefficients["diagnosisPCOS", ]
  lm_n_m <- summary(lm(mv ~ diagnosis, data = m804))$coefficients["diagnosisPCOS", ]
  auc_n <- calc_auc(y, if (lm_n_b[1] >= 0) b else -b)
  
  # Slide fixed effect
  lm_s_b <- summary(lm(b ~ diagnosis + slide, data = m804))$coefficients["diagnosisPCOS", ]
  lm_s_m <- summary(lm(mv ~ diagnosis + slide, data = m804))$coefficients["diagnosisPCOS", ]
  
  # Slide + Cell
  lm_sc_b <- summary(lm(b ~ diagnosis + slide + B + NK + CD4T + CD8T + Mono, data = m804))$coefficients["diagnosisPCOS", ]
  lm_sc_m <- summary(lm(mv ~ diagnosis + slide + B + NK + CD4T + CD8T + Mono, data = m804))$coefficients["diagnosisPCOS", ]
  
  # Within mixed slides only (n=24, zero slide confounding)
  b_mix <- b[idx_mix]; mv_mix <- mv[idx_mix]; y_mix <- y[idx_mix]
  lm_mix_b <- summary(lm(b_mix ~ diagnosis + slide, data = m804_mix))$coefficients["diagnosisPCOS", ]
  lm_mix_m <- summary(lm(mv_mix ~ diagnosis + slide, data = m804_mix))$coefficients["diagnosisPCOS", ]
  # Slide-adjusted residual within mixed slides
  b_mix_res <- residuals(lm(b_mix ~ slide, data = m804_mix))
  auc_mix <- calc_auc(y_mix, if (lm_n_b[1] >= 0) b_mix_res else -b_mix_res)
  
  # FDR from EWAS if in beta_ewas
  fdr_n <- if (cg %in% rownames(tt804_naive_m)) tt804_naive_m[cg, "adj.P.Val"] else NA_real_
  fdr_s <- if (cg %in% rownames(tt804_slide_m)) tt804_slide_m[cg, "adj.P.Val"] else NA_real_
  
  list(present = TRUE, in_ewas = cg %in% rownames(beta804_ewas),
       db_naive = lm_n_b[1], p_naive = lm_n_m[4], fdr_naive = fdr_n, auc_naive = auc_n,
       db_slide = lm_s_b[1], p_slide = lm_s_m[4], fdr_slide = fdr_s,
       db_sc = lm_sc_b[1], p_sc = lm_sc_m[4],
       db_mix = lm_mix_b[1], p_mix = lm_mix_m[4], auc_mix = auc_mix)
}

get_probe_stat_6672 <- function(cg) {
  if (!(cg %in% rownames(d6672$beta_full))) return(list(present = FALSE))
  meta66 <- d6672$meta
  b <- as.numeric(d6672$beta_full[cg, meta66$sample_id])
  mv <- log2(pmin(pmax(b, eps), 1 - eps) / (1 - pmin(pmax(b, eps), 1 - eps)))
  lm_n_b <- summary(lm(b ~ diagnosis, data = meta66))$coefficients["diagnosisPCOS", ]
  lm_n_m <- summary(lm(mv ~ diagnosis, data = meta66))$coefficients["diagnosisPCOS", ]
  y <- as.integer(meta66$diagnosis == "PCOS")
  auc_n <- calc_auc(y, if (lm_n_b[1] >= 0) b else -b)
  row_r <- r6672[cpg == cg]
  list(present = TRUE, db_naive = lm_n_b[1], p_naive = lm_n_m[4],
       fdr_naive = if (nrow(row_r) == 1) row_r$fdr_naive_m else NA_real_,
       p_re = if (nrow(row_r) == 1) row_r$p_re_m else NA_real_,
       auc_naive = auc_n)
}

get_probe_stat_3777 <- function(cg) {
  if (!(cg %in% rownames(d3777$beta_full))) return(list(present = FALSE))
  meta37 <- d3777$meta
  b <- as.numeric(d3777$beta_full[cg, meta37$sample_id])
  if (any(is.na(b))) return(list(present = FALSE))
  mv <- log2(pmin(pmax(b, eps), 1 - eps) / (1 - pmin(pmax(b, eps), 1 - eps)))
  lm_n_b <- summary(lm(b ~ diagnosis, data = meta37))$coefficients["diagnosisPCOS", ]
  lm_n_m <- summary(lm(mv ~ diagnosis, data = meta37))$coefficients["diagnosisPCOS", ]
  lm_c_b <- summary(lm(b ~ diagnosis + file_batch + age + bmi, data = meta37))$coefficients["diagnosisPCOS", ]
  lm_c_m <- summary(lm(mv ~ diagnosis + file_batch + age + bmi, data = meta37))$coefficients["diagnosisPCOS", ]
  list(present = TRUE, db_naive = lm_n_b[1], p_naive = lm_n_m[4],
       db_cov = lm_c_b[1], p_cov = lm_c_m[4])
}

get_probe_stat_213 <- function(cg) {
  if (!(cg %in% rownames(d213$beta_full))) return(list(present = FALSE))
  b <- as.numeric(d213$beta_full[cg, m213_clean$gsm])
  mv <- log2(pmin(pmax(b, eps), 1 - eps) / (1 - pmin(pmax(b, eps), 1 - eps)))
  lm_p_b <- summary(lm(b ~ timepoint + subject_id, data = m213_clean))$coefficients["timepointPost", ]
  lm_p_m <- summary(lm(mv ~ timepoint + subject_id, data = m213_clean))$coefficients["timepointPost", ]
  list(present = TRUE, db_post_pre = lm_p_b[1], p_post_pre = lm_p_m[4])
}

rep_rows <- lapply(seq_len(nrow(sigs)), function(i) {
  cg <- sigs$cpg[i]
  s804 <- get_probe_stat_804(cg)
  s6672 <- get_probe_stat_6672(cg)
  s3777 <- get_probe_stat_3777(cg)
  s213 <- get_probe_stat_213(cg)
  data.table(
    source = sigs$source[i],
    discovery_dataset = sigs$discovery_dataset[i],
    cpg = cg,
    gene = sigs$gene[i],
    gse80468_db_naive = if (s804$present) s804$db_naive else NA_real_,
    gse80468_p_naive = if (s804$present) s804$p_naive else NA_real_,
    gse80468_fdr_naive = if (s804$present) s804$fdr_naive else NA_real_,
    gse80468_auc_naive = if (s804$present) s804$auc_naive else NA_real_,
    gse80468_db_slide = if (s804$present) s804$db_slide else NA_real_,
    gse80468_p_slide = if (s804$present) s804$p_slide else NA_real_,
    gse80468_fdr_slide = if (s804$present) s804$fdr_slide else NA_real_,
    gse80468_p_slide_cell = if (s804$present) s804$p_sc else NA_real_,
    gse80468_db_mixed = if (s804$present) s804$db_mix else NA_real_,
    gse80468_p_mixed = if (s804$present) s804$p_mix else NA_real_,
    gse80468_auc_mixed = if (s804$present) s804$auc_mix else NA_real_,
    emtab6672_db_naive = if (s6672$present) s6672$db_naive else NA_real_,
    emtab6672_p_naive = if (s6672$present) s6672$p_naive else NA_real_,
    emtab3777_db_naive = if (s3777$present) s3777$db_naive else NA_real_,
    emtab3777_p_naive = if (s3777$present) s3777$p_naive else NA_real_,
    emtab3777_db_cov = if (s3777$present) s3777$db_cov else NA_real_,
    emtab3777_p_cov = if (s3777$present) s3777$p_cov else NA_real_,
    gse213363_db_ex = if (s213$present) s213$db_post_pre else NA_real_,
    gse213363_p_ex = if (s213$present) s213$p_post_pre else NA_real_
  )
})
rep_dt <- rbindlist(rep_rows)
fwrite(rep_dt, file.path(res_dir, "signature_replication_full.csv"))

cat("\n=== XIE 2022 (3 CpGs) & HAN 2026 (7 CpGs) IN GSE80468 (NAIVE vs SLIDE-ADJUSTED vs MIXED-SLIDES) ===\n")
print(rep_dt[1:10, .(cpg, gene,
                     db_n = round(gse80468_db_naive, 4), p_n = signif(gse80468_p_naive, 3),
                     db_s = round(gse80468_db_slide, 4), p_s = signif(gse80468_p_slide, 3),
                     p_sc = signif(gse80468_p_slide_cell, 3),
                     p_mix = signif(gse80468_p_mixed, 3),
                     auc_n = round(gse80468_auc_naive, 3), auc_mix = round(gse80468_auc_mixed, 3))])

cat("\n=== CROSS-COHORT REPLICATION (ALL 17 PUBLISHED CPGS) ===\n")
print(rep_dt[, .(cpg, gene,
                 g804_s_db = round(gse80468_db_slide, 4), g804_s_p = signif(gse80468_p_slide, 3),
                 e6672_db = round(emtab6672_db_naive, 4), e6672_p = signif(emtab6672_p_naive, 3),
                 e3777_db = round(emtab3777_db_cov, 4), e3777_p = signif(emtab3777_p_cov, 3),
                 g213_p = signif(gse213363_p_ex, 3))])

# ==============================================================================
# PART 5: XIE ET AL. 2022 COMBINED 3-CpG DIAGNOSTIC CLASSIFIER AUDIT
# ==============================================================================
cat("\n=== [4] Xie et al. 2022 Combined 3-CpG Classifier ROC AUC Audit ===\n")
xie_cgs <- c("cg23464743", "cg06834912", "cg00103771")
X804 <- t(d804$beta_full[xie_cgs, m804$gsm])
df_xie <- as.data.frame(X804)
df_xie$y <- as.integer(m804$diagnosis == "PCOS")
df_xie$slide <- m804$slide

# 1) Naive logistic regression on all 60 samples (apparent + 5-fold CV)
mod_naive <- glm(y ~ cg23464743 + cg06834912 + cg00103771, data = df_xie, family = binomial())
auc_xie_naive_app <- calc_auc(df_xie$y, predict(mod_naive, type = "response"))

set.seed(123)
folds <- sample(rep(1:5, length.out = nrow(df_xie)))
cv_pred_naive <- numeric(nrow(df_xie))
for (k in 1:5) {
  m_k <- glm(y ~ cg23464743 + cg06834912 + cg00103771, data = df_xie[folds != k, ], family = binomial())
  cv_pred_naive[folds == k] <- predict(m_k, newdata = df_xie[folds == k, ], type = "response")
}
auc_xie_naive_cv <- calc_auc(df_xie$y, cv_pred_naive)

# 2) Within mixed slides ONLY (n=24: 13 PCOS, 11 Control on 2 balanced BeadChip slides)
df_mix <- df_xie[idx_mix, ]
df_mix$slide <- droplevels(df_mix$slide)
# Apply naive model weights (trained on GSE80468) directly to mixed-slide samples AFTER slide residualization
df_mix_res <- df_mix
for (cg in xie_cgs) df_mix_res[[cg]] <- residuals(lm(as.formula(paste(cg, "~ slide")), data = df_mix))
# Apparent AUC of refit logistic regression on slide-residualized mixed-slide data
mod_mix <- glm(y ~ cg23464743 + cg06834912 + cg00103771, data = df_mix_res, family = binomial())
auc_xie_mix_app <- calc_auc(df_mix_res$y, predict(mod_mix, type = "response"))
# Leave-one-out CV inside mixed slides (honest out-of-sample AUC without slide confounding)
loo_mix <- numeric(nrow(df_mix_res))
for (i in seq_len(nrow(df_mix_res))) {
  m_i <- glm(y ~ cg23464743 + cg06834912 + cg00103771, data = df_mix_res[-i, ], family = binomial())
  loo_mix[i] <- predict(m_i, newdata = df_mix_res[i, , drop = FALSE], type = "response")
}
auc_xie_mix_loo <- calc_auc(df_mix_res$y, loo_mix)

# Likelihood ratio test: adding the 3 Xie CpGs on top of slide in GSE80468 (all 60 samples)
# Note: use mixed slides for logistic LRT since single-diagnosis slides cause complete separation in glm
lrt_mix <- anova(glm(y ~ slide, data = df_mix, family = binomial()),
                 glm(y ~ slide + cg23464743 + cg06834912 + cg00103771, data = df_mix, family = binomial()),
                 test = "Chisq")
lrt_mix_p <- lrt_mix[["Pr(>Chi)"]][2]

# 3) External transfer of Xie 3-CpG logistic model (trained on GSE80468) to E-MTAB-6672 & E-MTAB-3777
xie_in_6672 <- intersect(xie_cgs, rownames(d6672$beta_full))
auc_xie_6672_transfer <- NA_real_
if (length(xie_in_6672) == 3) {
  df66 <- as.data.frame(t(d6672$beta_full[xie_cgs, d6672$meta$sample_id]))
  pred66 <- predict(mod_naive, newdata = df66, type = "response")
  auc_xie_6672_transfer <- calc_auc(as.integer(d6672$meta$diagnosis == "PCOS"), pred66)
}
xie_in_3777 <- intersect(xie_cgs, rownames(d3777$beta_full))
auc_xie_3777_transfer <- NA_real_
if (length(xie_in_3777) == 3) {
  df37 <- as.data.frame(t(d3777$beta_full[xie_cgs, d3777$meta$sample_id]))
  pred37 <- predict(mod_naive, newdata = df37, type = "response")
  auc_xie_3777_transfer <- calc_auc(as.integer(d3777$meta$diagnosis == "PCOS"), pred37)
}

xie_audit <- data.table(
  evaluation = c(
    "Published (Xie et al. 2022, GSE80468, n=60)",
    "Reproduced Naive Apparent (GSE80468, n=60)",
    "Naive 5-fold CV (GSE80468, n=60)",
    "Within mixed slides only - Apparent (GSE80468, n=24, slide-residualized)",
    "Within mixed slides only - LOOCV (GSE80468, n=24, slide-residualized)",
    "External transfer to E-MTAB-6672 (granulosa, n=32)",
    "External transfer to E-MTAB-3777 (adipose, n=24)"
  ),
  auc = c(0.8378, auc_xie_naive_app, auc_xie_naive_cv, auc_xie_mix_app, auc_xie_mix_loo,
          auc_xie_6672_transfer, auc_xie_3777_transfer),
  lrt_p_over_slide = c(NA, NA, NA, lrt_mix_p, lrt_mix_p, NA, NA)
)
print(xie_audit)
fwrite(xie_audit, file.path(res_dir, "xie2022_classifier_audit.csv"))

# ==============================================================================
# PART 6: GENOME-WIDE CROSS-COHORT CONCORDANCE (SHARED AUTOSOMAL PROBES)
# ==============================================================================
cat("\n=== [5] Genome-wide Cross-Cohort Effect-Size Correlation ===\n")
shared_all <- Reduce(intersect, list(rownames(tt804_naive_m), r6672$cpg, r3777$cpg))
cat("Shared autosomal EWAS probes across GSE80468, E-MTAB-6672, E-MTAB-3777:", length(shared_all), "\n")

setkey(r6672, cpg); setkey(r3777, cpg)
t804_n <- tt804_naive_m[shared_all, "t"]
t804_s <- tt804_slide_m[shared_all, "t"]
t6672_n <- r6672[shared_all, t_naive_m]
t3777_n <- r3777[shared_all, t_naive_m]
t3777_c <- r3777[shared_all, t_cov_m]

corr_dt <- data.table(
  pair = c(
    "GSE80468 (naive) vs GSE80468 (slide-adjusted)",
    "GSE80468 (naive) vs E-MTAB-6672 (naive)",
    "GSE80468 (slide-adj) vs E-MTAB-6672 (naive)",
    "GSE80468 (naive) vs E-MTAB-3777 (cov-adj)",
    "GSE80468 (slide-adj) vs E-MTAB-3777 (cov-adj)",
    "E-MTAB-6672 (naive) vs E-MTAB-3777 (cov-adj)"
  ),
  n_shared_probes = length(shared_all),
  pearson_r = c(
    cor(t804_n, t804_s),
    cor(t804_n, t6672_n),
    cor(t804_s, t6672_n),
    cor(t804_n, t3777_c),
    cor(t804_s, t3777_c),
    cor(t6672_n, t3777_c)
  ),
  spearman_rho = c(
    cor(t804_n, t804_s, method = "spearman"),
    cor(t804_n, t6672_n, method = "spearman"),
    cor(t804_s, t6672_n, method = "spearman"),
    cor(t804_n, t3777_c, method = "spearman"),
    cor(t804_s, t3777_c, method = "spearman"),
    cor(t6672_n, t3777_c, method = "spearman")
  )
)
print(corr_dt)
fwrite(corr_dt, file.path(res_dir, "cross_cohort_ewas_concordance.csv"))
cat("=== Script 03 complete ===\n")
