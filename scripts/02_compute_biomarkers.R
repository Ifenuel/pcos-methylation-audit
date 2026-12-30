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
  library(EpiDISH)
  library(DunedinPACE)
  library(data.table)
  library(dplyr)
})

data(cent12CT.m)

anti_trafo_horvath <- function(x, adult.age = 20) {
  ifelse(x < 0, (1 + adult.age) * exp(x) - 1, (1 + adult.age) * x + adult.age)
}

compute_linear_score <- function(beta_mat, cpgs, weights, intercept = 0, transform_fn = NULL) {
  present <- intersect(cpgs, rownames(beta_mat))
  idx <- match(present, cpgs)
  w <- weights[idx]
  sub_b <- beta_mat[present, , drop = FALSE]
  if (anyNA(sub_b)) {
    rm_means <- rowMeans(sub_b, na.rm = TRUE)
    rm_means[is.na(rm_means)] <- 0.5
    na_idx <- which(is.na(sub_b), arr.ind = TRUE)
    sub_b[na_idx] <- rm_means[na_idx[, 1]]
  }
  scores <- as.numeric(crossprod(w, sub_b)) + intercept
  if (!is.null(transform_fn)) scores <- transform_fn(scores)
  names(scores) <- colnames(beta_mat)
  list(
    scores = scores,
    n_total = length(cpgs),
    n_present = length(present),
    pct_present = round(100 * length(present) / length(cpgs), 2)
  )
}

kora <- fread("weights/gadd2022/Weights_files/KORA_weights_finalised_120121.csv")
lbc  <- fread("weights/gadd2022/Weights_files/LBC_weights_finalised_120121.csv")
grim <- fread("weights/biolearn/biolearn/data/GrimAgeV2.csv")

read_biolearn_csv <- function(fn) {
  df <- fread(file.path("weights/biolearn/biolearn/data", fn))
  colnames(df)[1] <- sub("^\\ufeff", "", colnames(df)[1])
  df
}

w_bmi  <- read_biolearn_csv("BMI_McCartney.csv")
w_bfat <- read_biolearn_csv("BodyFatMcCartney.csv")
w_hdl  <- read_biolearn_csv("HDLCholesterolMcCartney.csv")
w_smk  <- read_biolearn_csv("Smoking.csv")
w_tl   <- read_biolearn_csv("DNAmTL.csv")
w_horv <- read_biolearn_csv("Horvath1.csv")
w_phen <- read_biolearn_csv("PhenoAge.csv")
w_hann <- read_biolearn_csv("Hannum.csv")

weight_specs <- list()

# First/second-generation epigenetic clocks (for direct replication of Miranda Furtado 2024 & Garma 2024)
weight_specs$Horvath_Age <- list(cpgs = w_horv$CpGmarker, weights = w_horv$CoefficientTraining,
                                 intercept = 0.696, transform = anti_trafo_horvath, source = "Horvath2013")
phen_int <- w_phen$CoefficientTraining[tolower(w_phen$CpGmarker) == "intercept"]
phen_cpg <- w_phen[tolower(w_phen$CpGmarker) != "intercept", ]
weight_specs$PhenoAge <- list(cpgs = phen_cpg$CpGmarker, weights = phen_cpg$CoefficientTraining,
                              intercept = ifelse(length(phen_int) == 1, phen_int, 60.664), transform = NULL, source = "Levine2018")
weight_specs$Hannum_Age <- list(cpgs = w_hann$CpGmarker, weights = w_hann$CoefficientTraining,
                                intercept = 0, transform = NULL, source = "Hannum2013")

# Lu 2019 DNAmTL
tl_int <- w_tl$CoefficientTraining[tolower(w_tl$CpGmarker) == "intercept"]
tl_cpg <- w_tl[tolower(w_tl$CpGmarker) != "intercept", ]
weight_specs$DNAmTL <- list(cpgs = tl_cpg$CpGmarker, weights = tl_cpg$CoefficientTraining,
                            intercept = ifelse(length(tl_int) == 1, tl_int, 0), transform = NULL, source = "Lu2019")

# McCartney 2018 lifestyle/metabolic EpiScores
weight_specs$EpiScore_BMI     <- list(cpgs = w_bmi$CpGmarker,  weights = w_bmi$CoefficientTraining,  intercept = 0, transform = NULL, source = "McCartney2018")
weight_specs$EpiScore_BodyFat <- list(cpgs = w_bfat$CpGmarker, weights = w_bfat$CoefficientTraining, intercept = 0, transform = NULL, source = "McCartney2018")
weight_specs$EpiScore_HDL     <- list(cpgs = w_hdl$CpGmarker,  weights = w_hdl$CoefficientTraining,  intercept = 0, transform = NULL, source = "McCartney2018")
weight_specs$EpiScore_Smoking <- list(cpgs = w_smk$CpGmarker,  weights = w_smk$CoefficientTraining,  intercept = 0, transform = NULL, source = "McCartney2018")

# Gadd 2022 KORA protein EpiScores
kora_targets <- c(
  "EpiScore_CRP_Gadd"          = "CRP",
  "EpiScore_SHBG_Gadd"         = "SHBG",
  "EpiScore_Adiponectin_Gadd"  = "Adiponectin",
  "EpiScore_IGFBP1_Gadd"       = "IGFBP-1",
  "EpiScore_InsulinRec_Gadd"   = "Insulin receptor",
  "EpiScore_TNFRSF1B_Gadd"     = "TNFRSF1B",
  "EpiScore_MMP9_Gadd"         = "MMP-9"
)
for (nm in names(kora_targets)) {
  sub_k <- kora[kora$Short_name == kora_targets[[nm]], ]
  stopifnot(nrow(sub_k) > 0)
  weight_specs[[nm]] <- list(cpgs = sub_k$CpG.site, weights = sub_k$Coefficient, intercept = 0, transform = NULL, source = "Gadd2022_KORA")
}

# Gadd 2022 LBC FGF-21
sub_fgf <- lbc[lbc$Predictor == "FGF.21", ]
stopifnot(nrow(sub_fgf) > 0)
weight_specs$EpiScore_FGF21_Gadd <- list(cpgs = sub_fgf$CpG_Site, weights = sub_fgf$Coefficient, intercept = 0, transform = NULL, source = "Gadd2022_LBC")

# Lu 2022 GrimAge v2 DNAm protein/metabolic surrogates (CpG-only where Age term exists)
grim_targets <- c(
  "DNAm_PAI1"       = "DNAmPAI1",
  "DNAm_logCRP"     = "DNAmlogCRP",
  "DNAm_Leptin"     = "DNAmLeptin",
  "DNAm_logA1C"     = "DNAmlogA1C",
  "DNAm_GDF15_CpG"  = "DNAmGDF15"
)
for (nm in names(grim_targets)) {
  sub_g <- grim[grim$Y.pred == grim_targets[[nm]], ]
  int_v <- sub_g$beta[sub_g$var == "Intercept"]
  cpg_g <- sub_g[grepl("^(cg|ch\\.)", sub_g$var), ]
  weight_specs[[nm]] <- list(cpgs = cpg_g$var, weights = cpg_g$beta,
                             intercept = ifelse(length(int_v) == 1, int_v, 0), transform = NULL, source = "Lu2022_GrimAgeV2")
}

process_cohort <- function(rds_path, cohort_name) {
  cat("\n=== Computing biomarkers for", cohort_name, "===\n")
  obj <- readRDS(rds_path)
  meta <- as.data.frame(obj$meta)
  beta_full <- obj$beta_full

  # 1. EpiDISH 12-cell deconvolution (RPC)
  epi_res <- epidish(beta.m = beta_full, ref.m = cent12CT.m, method = "RPC")
  cells <- as.data.frame(epi_res$estF)
  colnames(cells) <- sub("^Baso$", "Bas", colnames(cells))
  colnames(cells) <- sub("^CD4Tnv$", "CD4nv", colnames(cells))
  colnames(cells) <- sub("^CD4Tmem$", "CD4mem", colnames(cells))
  colnames(cells) <- sub("^CD8Tnv$", "CD8nv", colnames(cells))
  colnames(cells) <- sub("^CD8Tmem$", "CD8mem", colnames(cells))
  cells$gsm <- rownames(cells)
  lymph_cols <- c("Bmem", "Bnv", "CD4mem", "CD4nv", "CD8mem", "CD8nv", "NK", "Treg")
  cells$Lymph_total <- rowSums(cells[, lymph_cols])
  cells$DNAm_NLR <- cells$Neu / pmax(cells$Lymph_total, 1e-4)
  cells$CD4_nv_mem_ratio <- cells$CD4nv / pmax(cells$CD4mem, 1e-4)
  cells$CD8_nv_mem_ratio <- cells$CD8nv / pmax(cells$CD8mem, 1e-4)
  cells$CD4_nv_frac <- cells$CD4nv / pmax(cells$CD4nv + cells$CD4mem, 1e-4)
  cells$CD8_nv_frac <- cells$CD8nv / pmax(cells$CD8nv + cells$CD8mem, 1e-4)

  # 2. DunedinPACE
  pace_out <- PACEProjector(beta_full)
  pace_vec <- as.numeric(pace_out$DunedinPACE)
  names(pace_vec) <- names(pace_out$DunedinPACE)
  pace_cpgs <- DunedinPACE::getRequiredProbes()$DunedinPACE
  pace_present <- length(intersect(pace_cpgs, rownames(beta_full)))
  cat("DunedinPACE (", cohort_name, "): mean=", round(mean(pace_vec, na.rm=TRUE), 4),
      " sd=", round(sd(pace_vec, na.rm=TRUE), 4),
      " probes=", pace_present, "/", length(pace_cpgs), "\n")

  # Prepare NA-masked subset ONLY for needed biomarker CpGs (saves massive RAM!)
  all_needed_cpgs <- unique(unlist(lapply(weight_specs, function(x) x$cpgs)))
  present_needed <- intersect(all_needed_cpgs, rownames(beta_full))
  beta_sub <- beta_full[present_needed, , drop = FALSE]
  if (!is.null(obj$beta_masked)) {
    beta_sub <- obj$beta_masked[present_needed, , drop = FALSE]
  } else if (!is.null(obj$failed_mask)) {
    fm_sub <- obj$failed_mask[present_needed, , drop = FALSE]
    beta_sub[fm_sub] <- NA
    rm(fm_sub)
  }
  rm(obj, beta_full, epi_res); gc()

  out_df <- left_join(meta, cells, by = "gsm")
  out_df$DunedinPACE <- pace_vec[out_df$gsm]

  cov_rows <- list(
    DunedinPACE = data.frame(cohort = cohort_name, biomarker = "DunedinPACE", source = "Belsky2022",
                             n_cpgs_total = length(pace_cpgs), n_cpgs_present = pace_present,
                             pct_present = round(100 * pace_present / length(pace_cpgs), 2))
  )
  for (nm in names(weight_specs)) {
    sp <- weight_specs[[nm]]
    res <- compute_linear_score(beta_sub, sp$cpgs, sp$weights, sp$intercept, sp$transform)
    out_df[[nm]] <- res$scores[out_df$gsm]
    cov_rows[[nm]] <- data.frame(
      cohort = cohort_name, biomarker = nm, source = sp$source,
      n_cpgs_total = res$n_total, n_cpgs_present = res$n_present, pct_present = res$pct_present
    )
  }
  rm(beta_sub); gc()

  fwrite(out_df, file.path("results", paste0("biomarkers_", cohort_name, ".csv")))
  bind_rows(cov_rows)
}

cov804 <- process_cohort("data/processed/GSE80468_noob.rds", "GSE80468")
cov213 <- process_cohort("data/processed/GSE213363_noob.rds", "GSE213363")
cov_all <- bind_rows(cov804, cov213)
fwrite(cov_all, "results/biomarker_cpg_coverage.csv")
print(cov_all)
cat("=== DONE 02_compute_biomarkers.R ===\n")
