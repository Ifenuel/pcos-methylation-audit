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
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(lme4)
  library(lmerTest)
  library(limma)
})

dir.create("results", showWarnings = FALSE, recursive = TRUE)

b804 <- fread("results/biomarkers_GSE80468.csv")
b213_raw <- fread("results/biomarkers_GSE213363.csv")
pairs213 <- fread("results/snp_pair_check_GSE213363.csv")

# Filter GSE80468 to QC-passing samples
b804 <- b804[b804$qc_pass == TRUE, ]

# Define the three GSE213363 analytic cohorts
# Cohort A: all 56 as-labelled pairs (112 samples)
# Cohort B (Primary): QC-passed + within-pair SNP r > 0.90 (excludes S1, S12 [QC] and S10, S11, S22 [SNP mismatch]) -> 51 pairs
# Cohort C (Strict independent): Cohort B minus the 3 cross-arm genetically identical pairs (S18/S35, S19/S33, S28/S31) -> 45 pairs
mismatched_subs <- c("S10", "S11", "S22")
crossarm_dup_subs <- c("S18", "S35", "S19", "S33", "S28", "S31")
qc_failed_subs <- unique(b213_raw$subject_id[b213_raw$qc_pass == FALSE])

cat("GSE213363 excluded subjects:\n")
cat("  QC failed:", paste(qc_failed_subs, collapse=", "), "\n")
cat("  SNP mismatched:", paste(mismatched_subs, collapse=", "), "\n")
cat("  Cross-arm genetically identical:", paste(crossarm_dup_subs, collapse=", "), "\n")

b213_A <- b213_raw
b213_B <- b213_raw[!(b213_raw$subject_id %in% c(qc_failed_subs, mismatched_subs)), ]
b213_C <- b213_B[!(b213_B$subject_id %in% crossarm_dup_subs), ]

cat("Analysis N: GSE80468 =", nrow(b804), "(PCOS:", sum(b804$diagnosis=="PCOS"), "Control:", sum(b804$diagnosis=="Control"), ")\n")
cat("Analysis N: GSE213363 Cohort A (as-labelled) =", nrow(b213_A)/2, "pairs | Cohort B (primary QC+SNP) =",
    nrow(b213_B)/2, "pairs | Cohort C (strict indep) =", nrow(b213_C)/2, "pairs\n")

# Define panels
primary_panel <- c(
  "DunedinPACE", "DNAmTL",
  "EpiScore_BMI", "EpiScore_BodyFat", "EpiScore_HDL", "EpiScore_Smoking",
  "EpiScore_CRP_Gadd", "DNAm_logCRP", "DNAm_PAI1", "DNAm_GDF15_CpG",
  "EpiScore_TNFRSF1B_Gadd", "EpiScore_MMP9_Gadd",
  "EpiScore_SHBG_Gadd", "EpiScore_Adiponectin_Gadd", "EpiScore_IGFBP1_Gadd",
  "EpiScore_InsulinRec_Gadd", "EpiScore_FGF21_Gadd", "DNAm_logA1C", "DNAm_Leptin"
)
replication_clocks <- c("Horvath_Age", "PhenoAge", "Hannum_Age")
cell_cols <- c("Bas", "Bmem", "Bnv", "CD4mem", "CD4nv", "CD8mem", "CD8nv", "Eos", "Mono", "Neu", "NK", "Treg")
immune_panel <- c(cell_cols, "DNAm_NLR", "CD4_nv_mem_ratio", "CD8_nv_mem_ratio", "CD4_nv_frac", "CD8_nv_frac")

# Add leukocyte PCs to any cohort dataframe
add_cell_pcs <- function(dt) {
  df <- as.data.frame(dt)
  pca <- prcomp(df[, cell_cols], center = TRUE, scale. = TRUE)
  ve <- cumsum(pca$sdev^2 / sum(pca$sdev^2))
  k <- which(ve >= 0.90)[1]
  for (j in seq_len(ncol(pca$x))) df[[paste0("cell_PC", j)]] <- pca$x[, j]
  list(df = df, k = k, var_explained = ve[k])
}

p804 <- add_cell_pcs(b804); b804 <- p804$df; k804 <- p804$k
cat("GSE80468 leukocyte PCs >=90% var: k =", k804, sprintf("(%.1f%%)\n", 100*p804$var_explained))

b804$diagnosis  <- factor(b804$diagnosis, levels = c("Control", "PCOS"))
b804$sentrix_id <- factor(b804$sentrix_id)

cat("\n=== GSE80468 Sentrix ID x Diagnosis ===\n")
print(table(b804$sentrix_id, b804$diagnosis))

# ==============================================================================
# PART 1: GSE80468 Case-Control Models (Primary, Replication Clocks, Immune)
# ==============================================================================
fit_804_panel <- function(vars, panel_label) {
  pc_terms <- paste0("cell_PC", 1:k804, collapse = " + ")
  rows <- list()
  for (v in vars) {
    df <- b804
    df$y <- df[[v]]
    sd_y <- sd(df$y, na.rm = TRUE)

    m_noslide <- lm(y ~ diagnosis, data = df)
    m_unadj   <- lm(y ~ diagnosis + sentrix_id, data = df)
    m_cell_ns <- lm(as.formula(paste("y ~ diagnosis +", pc_terms)), data = df)
    m_cell    <- lm(as.formula(paste("y ~ diagnosis + sentrix_id +", pc_terms)), data = df)
    m_cell11  <- lm(as.formula(paste("y ~ diagnosis + sentrix_id +", paste(cell_cols[-1], collapse = " + "))), data = df)

    extract_lm <- function(mod, mod_name) {
      sm <- summary(mod)$coefficients
      if (!("diagnosisPCOS" %in% rownames(sm))) return(NULL)
      est <- sm["diagnosisPCOS", "Estimate"]
      se  <- sm["diagnosisPCOS", "Std. Error"]
      pval <- sm["diagnosisPCOS", "Pr(>|t|)"]
      ci <- confint(mod)["diagnosisPCOS", ]
      data.frame(
        cohort = "GSE80468", panel = panel_label, biomarker = v, model = mod_name,
        n = nobs(mod),
        mean_control = mean(df$y[df$diagnosis == "Control"], na.rm = TRUE),
        sd_control   = sd(df$y[df$diagnosis == "Control"], na.rm = TRUE),
        mean_pcos    = mean(df$y[df$diagnosis == "PCOS"], na.rm = TRUE),
        sd_pcos      = sd(df$y[df$diagnosis == "PCOS"], na.rm = TRUE),
        beta_raw = est, se_raw = se, ci_low_raw = ci[1], ci_high_raw = ci[2],
        beta_std = est / sd_y, se_std = se / sd_y,
        ci_low_std = ci[1] / sd_y, ci_high_std = ci[2] / sd_y,
        p_value = pval
      )
    }

    rows[[length(rows)+1]] <- extract_lm(m_noslide, "unadjusted_no_slide")
    rows[[length(rows)+1]] <- extract_lm(m_unadj, "unadjusted_slide")
    if (panel_label %in% c("primary", "replication_clocks")) {
      rows[[length(rows)+1]] <- extract_lm(m_cell_ns, "cell_PC_adjusted_no_slide")
      rows[[length(rows)+1]] <- extract_lm(m_cell, "cell_PC_adjusted_slide")
      rows[[length(rows)+1]] <- extract_lm(m_cell11, "cell_11_adjusted_slide")
      if (v != "EpiScore_BMI") {
        m_bmi_ns <- lm(y ~ diagnosis + EpiScore_BMI, data = df)
        m_bmi    <- lm(y ~ diagnosis + sentrix_id + EpiScore_BMI, data = df)
        rows[[length(rows)+1]] <- extract_lm(m_bmi_ns, "EpiScore_BMI_adjusted_no_slide")
        rows[[length(rows)+1]] <- extract_lm(m_bmi, "EpiScore_BMI_adjusted_slide")
      }
    }
  }
  bind_rows(rows) %>%
    group_by(model) %>%
    mutate(q_value = p.adjust(p_value, method = "BH")) %>%
    ungroup()
}

res804_primary <- fit_804_panel(primary_panel, "primary")
res804_clocks  <- fit_804_panel(replication_clocks, "replication_clocks")
res804_immune  <- fit_804_panel(immune_panel, "immune")
res804_all <- bind_rows(res804_primary, res804_clocks, res804_immune)
fwrite(res804_all, "results/models_GSE80468.csv")

cat("\n=== GSE80468 Primary Results (unadjusted_slide, sorted by p) ===\n")
print(res804_primary %>% filter(model == "unadjusted_slide") %>% arrange(p_value) %>%
        select(biomarker, beta_raw, beta_std, p_value, q_value) %>% head(12))
cat("\n=== GSE80468 Replication Clocks (unadjusted_slide) ===\n")
print(res804_clocks %>% filter(model == "unadjusted_slide") %>%
        select(biomarker, mean_control, mean_pcos, beta_raw, p_value, q_value))
cat("\n=== GSE80468 Top Immune Results (sorted by p) ===\n")
print(res804_immune %>% arrange(p_value) %>%
        select(biomarker, mean_control, mean_pcos, beta_std, p_value, q_value) %>% head(10))

# ==============================================================================
# PART 2: GSE80468 limma EWAS Audit (Unadjusted vs 12-Cell-Adjusted)
# ==============================================================================
cat("\n=== Running GSE80468 limma EWAS Audit ===\n")
obj804 <- readRDS("data/processed/GSE80468_noob.rds")
beta_ewas <- obj804$beta_ewas[, b804$gsm]
rm(obj804); gc()
b_clamp <- pmin(pmax(beta_ewas, 1e-4), 1 - 1e-4)
m_ewas <- log2(b_clamp / (1 - b_clamp))
rm(beta_ewas, b_clamp); gc()

calc_lambda <- function(pvals) {
  chisq <- qchisq(1 - pvals, df = 1)
  median(chisq, na.rm = TRUE) / qchisq(0.5, df = 1)
}

run_ewas <- function(design_formula, label) {
  des <- model.matrix(design_formula, data = b804)
  fit <- lmFit(m_ewas, des)
  fit <- eBayes(fit)
  tt <- topTable(fit, coef = "diagnosisPCOS", number = Inf, sort.by = "P")
  tt$cpg <- rownames(tt)
  list(
    summary = data.frame(
      model = label, n_probes = nrow(tt),
      n_fdr05 = sum(tt$adj.P.Val < 0.05), n_fdr10 = sum(tt$adj.P.Val < 0.10),
      n_p1e5  = sum(tt$P.Value < 1e-5),  n_p001  = sum(tt$P.Value < 0.001),
      min_p = min(tt$P.Value), min_fdr = min(tt$adj.P.Val),
      lambda = calc_lambda(tt$P.Value)
    ),
    top50 = head(tt, 50)
  )
}

ewas_naive    <- run_ewas(~ diagnosis, "naive_no_slide")
ewas_naive_pc <- run_ewas(as.formula(paste("~ diagnosis +", paste0("cell_PC", 1:k804, collapse = " + "))), "naive_cell_PC_adjusted")
ewas_unadj    <- run_ewas(~ diagnosis + sentrix_id, "unadjusted_slide")
ewas_pc       <- run_ewas(as.formula(paste("~ diagnosis + sentrix_id +", paste0("cell_PC", 1:k804, collapse = " + "))), "cell_PC_adjusted_slide")
ewas_11       <- run_ewas(as.formula(paste("~ diagnosis + sentrix_id +", paste(cell_cols[-1], collapse = " + "))), "cell_11_adjusted_slide")

ewas_summary <- bind_rows(ewas_naive$summary, ewas_naive_pc$summary, ewas_unadj$summary, ewas_pc$summary, ewas_11$summary)
fwrite(ewas_summary, "results/ewas_audit_GSE80468.csv")
fwrite(ewas_unadj$top50, "results/ewas_top50_unadj_GSE80468.csv")
fwrite(ewas_pc$top50, "results/ewas_top50_celladj_GSE80468.csv")
print(ewas_summary)
rm(m_ewas, ewas_unadj, ewas_pc, ewas_11); gc()

# ==============================================================================
# PART 3: GSE213363 Longitudinal Paired Models (Cohorts A=56, B=51 Primary, C=45 Strict)
# ==============================================================================
run_213_cohort <- function(dt_raw, cohort_tag, run_loso = FALSE) {
  pobj <- add_cell_pcs(dt_raw)
  df0 <- pobj$df
  k_pc <- pobj$k
  pc_terms <- paste0("cell_PC", 1:k_pc, collapse = " + ")
  df0$timepoint  <- factor(df0$timepoint, levels = c("Pre", "Post"))
  df0$arm        <- factor(df0$arm, levels = c("Aerobic", "Resistance"))
  df0$sentrix_id <- factor(df0$sentrix_id)
  df0$subject_id <- factor(df0$subject_id)

  cat(sprintf("\n=== GSE213363 [%s]: %d obs, %d pairs (Res=%d, Aer=%d), k_PC=%d (%.1f%%) ===\n",
              cohort_tag, nrow(df0), length(unique(df0$subject_id)),
              length(unique(df0$subject_id[df0$arm == "Resistance"])),
              length(unique(df0$subject_id[df0$arm == "Aerobic"])),
              k_pc, 100 * pobj$var_explained))

  fit_panel <- function(vars, panel_label) {
    lmm_rows <- list()
    ancova_rows <- list()
    loso_rows <- list()

    for (v in vars) {
      df <- df0
      df$y <- df[[v]]
      sd_pre <- sd(df$y[df$timepoint == "Pre"], na.rm = TRUE)

      extract_lmer <- function(mod, coef_name, mod_name) {
        sm <- summary(mod)$coefficients
        if (!(coef_name %in% rownames(sm))) return(NULL)
        est <- sm[coef_name, "Estimate"]
        se  <- sm[coef_name, "Std. Error"]
        df_s <- sm[coef_name, "df"]
        pval <- sm[coef_name, "Pr(>|t|)"]
        tcrit <- qt(0.975, df = max(df_s, 1))
        ci_l <- est - tcrit * se
        ci_h <- est + tcrit * se
        data.frame(
          cohort = cohort_tag, panel = panel_label, biomarker = v, model = mod_name, term = coef_name,
          n_obs = nobs(mod), n_subjects = length(unique(df$subject_id)),
          mean_pre  = mean(df$y[df$timepoint == "Pre"], na.rm = TRUE), sd_pre = sd_pre,
          mean_post = mean(df$y[df$timepoint == "Post"], na.rm = TRUE),
          sd_post   = sd(df$y[df$timepoint == "Post"], na.rm = TRUE),
          beta_raw = est, se_raw = se, ci_low_raw = ci_l, ci_high_raw = ci_h,
          beta_std = est / sd_pre, se_std = se / sd_pre,
          ci_low_std = ci_l / sd_pre, ci_high_std = ci_h / sd_pre,
          df = df_s, p_value = pval, singular = isSingular(mod)
        )
      }

      m_main <- suppressMessages(lmer(y ~ timepoint + arm + sentrix_id + (1 | subject_id), data = df, REML = TRUE))
      lmm_rows[[length(lmm_rows)+1]] <- extract_lmer(m_main, "timepointPost", "LMM_main_unadj")

      m_int <- suppressMessages(lmer(y ~ timepoint * arm + sentrix_id + (1 | subject_id), data = df, REML = TRUE))
      lmm_rows[[length(lmm_rows)+1]] <- extract_lmer(m_int, "timepointPost", "LMM_int_Aerobic_unadj")
      lmm_rows[[length(lmm_rows)+1]] <- extract_lmer(m_int, "timepointPost:armResistance", "LMM_int_TimeXArm_unadj")

      df_res <- df; df_res$arm <- relevel(df_res$arm, ref = "Resistance")
      m_int_res <- suppressMessages(lmer(y ~ timepoint * arm + sentrix_id + (1 | subject_id), data = df_res, REML = TRUE))
      lmm_rows[[length(lmm_rows)+1]] <- extract_lmer(m_int_res, "timepointPost", "LMM_int_Resistance_unadj")

      if (panel_label %in% c("primary", "replication_clocks")) {
        f_main_c <- as.formula(paste("y ~ timepoint + arm + sentrix_id +", pc_terms, "+ (1 | subject_id)"))
        f_int_c  <- as.formula(paste("y ~ timepoint * arm + sentrix_id +", pc_terms, "+ (1 | subject_id)"))
        m_main_c <- suppressMessages(lmer(f_main_c, data = df, REML = TRUE))
        m_int_c  <- suppressMessages(lmer(f_int_c, data = df, REML = TRUE))
        m_int_cr <- suppressMessages(lmer(f_int_c, data = df_res, REML = TRUE))
        lmm_rows[[length(lmm_rows)+1]] <- extract_lmer(m_main_c, "timepointPost", "LMM_main_cellPC_adj")
        lmm_rows[[length(lmm_rows)+1]] <- extract_lmer(m_int_c, "timepointPost", "LMM_int_Aerobic_cellPC_adj")
        lmm_rows[[length(lmm_rows)+1]] <- extract_lmer(m_int_cr, "timepointPost", "LMM_int_Resistance_cellPC_adj")
        lmm_rows[[length(lmm_rows)+1]] <- extract_lmer(m_int_c, "timepointPost:armResistance", "LMM_int_TimeXArm_cellPC_adj")
      }

      # ANCOVA: Post ~ Pre + arm
      wide_df <- df %>% select(subject_id, arm, timepoint, y) %>% pivot_wider(names_from = timepoint, values_from = y)
      m_anc <- lm(Post ~ Pre + arm, data = wide_df)
      sm_anc <- summary(m_anc)$coefficients
      ci_anc <- confint(m_anc)
      ancova_rows[[length(ancova_rows)+1]] <- data.frame(
        cohort = cohort_tag, panel = panel_label, biomarker = v, n_pairs = nrow(wide_df),
        pre_slope = sm_anc["Pre", "Estimate"], pre_slope_se = sm_anc["Pre", "Std. Error"],
        pre_slope_p = sm_anc["Pre", "Pr(>|t|)"],
        arm_Resistance_vs_Aerobic_beta = sm_anc["armResistance", "Estimate"],
        arm_se = sm_anc["armResistance", "Std. Error"],
        arm_ci_low = ci_anc["armResistance", 1], arm_ci_high = ci_anc["armResistance", 2],
        arm_beta_std = sm_anc["armResistance", "Estimate"] / sd_pre,
        arm_p = sm_anc["armResistance", "Pr(>|t|)"],
        r_squared = summary(m_anc)$r.squared
      )

      if (run_loso) {
        subs <- levels(df$subject_id)
        loso_betas <- numeric(length(subs)); loso_pvals <- numeric(length(subs))
        for (i in seq_along(subs)) {
          d_sub <- df[df$subject_id != subs[i], ]
          m_lo <- suppressMessages(tryCatch(
            lmer(y ~ timepoint + arm + sentrix_id + (1 | subject_id), data = d_sub, REML = TRUE),
            error = function(e) NULL
          ))
          if (!is.null(m_lo)) {
            sm_lo <- summary(m_lo)$coefficients
            loso_betas[i] <- sm_lo["timepointPost", "Estimate"]
            loso_pvals[i] <- sm_lo["timepointPost", "Pr(>|t|)"]
          } else {
            loso_betas[i] <- NA; loso_pvals[i] <- NA
          }
        }
        full_b <- summary(m_main)$coefficients["timepointPost", "Estimate"]
        loso_rows[[length(loso_rows)+1]] <- data.frame(
          cohort = cohort_tag, panel = panel_label, biomarker = v,
          full_beta_raw = full_b,
          loso_min_beta = min(loso_betas, na.rm = TRUE),
          loso_max_beta = max(loso_betas, na.rm = TRUE),
          loso_same_sign = all(sign(loso_betas) == sign(full_b), na.rm = TRUE),
          loso_min_p = min(loso_pvals, na.rm = TRUE),
          loso_max_p = max(loso_pvals, na.rm = TRUE)
        )
      }
    }

    list(
      lmm = bind_rows(lmm_rows) %>% group_by(model) %>% mutate(q_value = p.adjust(p_value, "BH")) %>% ungroup(),
      ancova = bind_rows(ancova_rows) %>% mutate(arm_q = p.adjust(arm_p, "BH")),
      loso = if (run_loso) bind_rows(loso_rows) else NULL
    )
  }

  r_prim <- fit_panel(primary_panel, "primary")
  r_clk  <- fit_panel(replication_clocks, "replication_clocks")
  r_imm  <- fit_panel(immune_panel, "immune")
  list(
    lmm = bind_rows(r_prim$lmm, r_clk$lmm, r_imm$lmm),
    ancova = bind_rows(r_prim$ancova, r_clk$ancova, r_imm$ancova),
    loso = if (run_loso) bind_rows(r_prim$loso, r_clk$loso, r_imm$loso) else NULL
  )
}

res213_B <- run_213_cohort(b213_B, "GSE213363_primary51", run_loso = TRUE)
res213_A <- run_213_cohort(b213_A, "GSE213363_aslabelled56", run_loso = FALSE)
res213_C <- run_213_cohort(b213_C, "GSE213363_strict45", run_loso = FALSE)

fwrite(res213_B$lmm,    "results/models_GSE213363_LMM_primary51.csv")
fwrite(res213_B$ancova, "results/models_GSE213363_ANCOVA_primary51.csv")
fwrite(res213_B$loso,   "results/models_GSE213363_LOSO_primary51.csv")
fwrite(bind_rows(res213_A$lmm, res213_B$lmm, res213_C$lmm),
       "results/models_GSE213363_LMM_all_cohorts.csv")
fwrite(bind_rows(res213_A$ancova, res213_B$ancova, res213_C$ancova),
       "results/models_GSE213363_ANCOVA_all_cohorts.csv")

cat("\n=== GSE213363 Primary (n=51) Top Primary LMM Main Time Effects (unadj) ===\n")
print(res213_B$lmm %>% filter(panel == "primary", model == "LMM_main_unadj") %>%
        arrange(p_value) %>% select(biomarker, beta_raw, beta_std, p_value, q_value) %>% head(12))
cat("\n=== GSE213363 Primary (n=51) Top Primary LMM Main Time Effects (cellPC_adj) ===\n")
print(res213_B$lmm %>% filter(panel == "primary", model == "LMM_main_cellPC_adj") %>%
        arrange(p_value) %>% select(biomarker, beta_raw, beta_std, p_value, q_value) %>% head(12))
cat("\n=== GSE213363 Primary (n=51) Replication Clocks (Horvath, PhenoAge, Hannum) ===\n")
print(res213_B$lmm %>% filter(panel == "replication_clocks", model %in% c("LMM_main_unadj", "LMM_int_Aerobic_unadj", "LMM_int_Resistance_unadj")) %>%
        select(biomarker, model, beta_raw, p_value, q_value))
cat("\n=== GSE213363 Primary (n=51) Top Immune LMM Main Time Effects ===\n")
print(res213_B$lmm %>% filter(panel == "immune", model == "LMM_main_unadj") %>%
        arrange(p_value) %>% select(biomarker, mean_pre, mean_post, beta_std, p_value, q_value) %>% head(10))

# Compare A (56), B (51), C (45) on primary main time effect
comp_abc <- bind_rows(res213_A$lmm, res213_B$lmm, res213_C$lmm) %>%
  filter(panel == "primary", model == "LMM_main_unadj") %>%
  select(cohort, biomarker, beta_std, p_value, q_value) %>%
  pivot_wider(names_from = cohort, values_from = c(beta_std, p_value, q_value))
fwrite(comp_abc, "results/sensitivity_cohorts_56_51_45_GSE213363.csv")

# ==============================================================================
# PART 4: Cross-Cohort Reversal Concordance (GSE80468 PCOS vs Control vs GSE213363 Post vs Pre)
# ==============================================================================
concordance_test <- function(m804_name, m213_name, lmm_df, label, panel_filter = "primary") {
  d804 <- res804_all %>% filter(panel == panel_filter, model == m804_name) %>%
    select(biomarker, beta_std_pcos = beta_std, p_pcos = p_value, q_pcos = q_value)
  d213 <- lmm_df %>% filter(panel == panel_filter, model == m213_name) %>%
    select(biomarker, beta_std_ex = beta_std, p_ex = p_value, q_ex = q_value)
  m <- inner_join(d804, d213, by = "biomarker")
  m$reversed <- (m$beta_std_pcos * m$beta_std_ex) < 0
  ct_p <- cor.test(m$beta_std_pcos, m$beta_std_ex, method = "pearson")
  ct_s <- cor.test(m$beta_std_pcos, m$beta_std_ex, method = "spearman")
  bt   <- binom.test(sum(m$reversed), nrow(m), p = 0.5)
  list(
    summary = data.frame(
      comparison = label, panel = panel_filter, n_biomarkers = nrow(m),
      n_reversed = sum(m$reversed), pct_reversed = round(100 * mean(m$reversed), 1),
      binom_p = bt$p.value,
      pearson_r = unname(ct_p$estimate), pearson_p = ct_p$p.value,
      spearman_rho = unname(ct_s$estimate), spearman_p = ct_s$p.value
    ),
    table = m %>% mutate(comparison = label)
  )
}

c1 <- concordance_test("unadjusted_slide", "LMM_main_unadj", res213_B$lmm, "primary51_unadjusted", "primary")
c2 <- concordance_test("cell_PC_adjusted_slide", "LMM_main_cellPC_adj", res213_B$lmm, "primary51_cellPC_adjusted_slide", "primary")
c2b <- concordance_test("unadjusted_no_slide", "LMM_main_unadj", res213_B$lmm, "primary51_unadjusted_noslide804", "primary")
c3 <- concordance_test("unadjusted_slide", "LMM_main_unadj", res213_B$lmm, "immune51_unadjusted", "immune")
c4 <- concordance_test("unadjusted_slide", "LMM_main_unadj", res213_A$lmm, "aslabelled56_unadjusted", "primary")
c5 <- concordance_test("unadjusted_slide", "LMM_main_unadj", res213_C$lmm, "strict45_unadjusted", "primary")

conc_summary <- bind_rows(c1$summary, c2$summary, c2b$summary, c3$summary, c4$summary, c5$summary)
conc_table   <- bind_rows(c1$table, c2$table, c2b$table, c3$table, c4$table, c5$table)
fwrite(conc_summary, "results/cross_cohort_concordance_summary.csv")
fwrite(conc_table,   "results/cross_cohort_concordance_table.csv")
cat("\n=== Cross-Cohort Concordance Summary ===\n")
print(conc_summary)
cat("=== DONE 03_statistical_models.R ===\n")
