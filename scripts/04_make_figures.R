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
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

dir.create("figures", showWarnings = FALSE, recursive = TRUE)

b804 <- fread("results/biomarkers_GSE80468.csv") %>% filter(qc_pass == TRUE)
b213_raw <- fread("results/biomarkers_GSE213363.csv")
mismatched_subs <- c("S10", "S11", "S22")
qc_failed_subs <- unique(b213_raw$subject_id[b213_raw$qc_pass == FALSE])
b213 <- b213_raw %>% filter(!(subject_id %in% c(qc_failed_subs, mismatched_subs)))

m213 <- fread("results/models_GSE213363_LMM_primary51.csv")
m804 <- fread("results/models_GSE80468.csv")
conc <- fread("results/cross_cohort_concordance_table.csv")
conc_sum <- fread("results/cross_cohort_concordance_summary.csv")
ewas_sum <- fread("results/ewas_audit_GSE80468.csv")
snp_pairs <- fread("results/snp_pair_check_GSE213363.csv")

# Clean publication theme (black text, white background, crisp axes)
theme_pub <- theme_classic(base_size = 11) +
  theme(
    text = element_text(color = "black"),
    axis.text = element_text(color = "black", size = 9.5),
    axis.title = element_text(color = "black", size = 10.5, face = "bold"),
    plot.title = element_text(color = "black", size = 11.5, face = "bold"),
    plot.subtitle = element_text(color = "black", size = 9),
    strip.text = element_text(color = "black", size = 9.5, face = "bold"),
    strip.background = element_rect(fill = "#F3F4F6", color = "black", linewidth = 0.5),
    legend.text = element_text(color = "black", size = 9),
    legend.title = element_text(color = "black", size = 9.5, face = "bold"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.5)
  )

# Clean biomarker labels
pretty_names <- c(
  "DunedinPACE" = "DunedinPACE",
  "DNAmTL" = "DNAmTL",
  "EpiScore_BMI" = "BMI (McCartney)",
  "EpiScore_BodyFat" = "Body Fat % (McCartney)",
  "EpiScore_HDL" = "HDL-C (McCartney)",
  "EpiScore_Smoking" = "Smoking (McCartney)",
  "EpiScore_CRP_Gadd" = "CRP (Gadd KORA)",
  "DNAm_logCRP" = "log-CRP (GrimAge v2)",
  "DNAm_PAI1" = "PAI-1 (GrimAge v2)",
  "DNAm_GDF15_CpG" = "GDF-15 CpG (GrimAge v2)",
  "EpiScore_TNFRSF1B_Gadd" = "TNFRSF1B (Gadd KORA)",
  "EpiScore_MMP9_Gadd" = "MMP-9 (Gadd KORA)",
  "EpiScore_SHBG_Gadd" = "SHBG (Gadd KORA)",
  "EpiScore_Adiponectin_Gadd" = "Adiponectin (Gadd KORA)",
  "EpiScore_IGFBP1_Gadd" = "IGFBP-1 (Gadd KORA)",
  "EpiScore_InsulinRec_Gadd" = "Insulin Rec. (Gadd KORA)",
  "EpiScore_FGF21_Gadd" = "FGF-21 (Gadd LBC)",
  "DNAm_logA1C" = "log-HbA1c (GrimAge v2)",
  "DNAm_Leptin" = "Leptin (GrimAge v2)"
)

# ==============================================================================
# PANEL A: Immune cell remodeling (DNAm-NLR and Treg): GSE213363 paired samples and GSE80468 case-control
# ==============================================================================
dfA_213 <- b213 %>%
  select(subject_id, arm, timepoint, DNAm_NLR, Treg, Neu) %>%
  mutate(
    group_label = paste0(arm, "\n", timepoint),
    group_label = factor(group_label, levels = c("Aerobic\nPre", "Aerobic\nPost", "Resistance\nPre", "Resistance\nPost")),
    cohort = "GSE213363 (Paired Exercise, n=51)"
  )
dfA_804 <- b804 %>%
  select(gsm, diagnosis, DNAm_NLR, Treg, Neu) %>%
  mutate(
    subject_id = gsm,
    arm = diagnosis,
    timepoint = diagnosis,
    group_label = factor(diagnosis, levels = c("Control", "PCOS")),
    cohort = "GSE80468 (Case-Control, n=60)"
  )

pA_nlr_213 <- ggplot(dfA_213, aes(x = factor(timepoint, levels = c("Pre", "Post")), y = DNAm_NLR, group = subject_id, color = arm)) +
  geom_line(alpha = 0.35, linewidth = 0.45) +
  geom_point(alpha = 0.55, size = 1.4) +
  stat_summary(aes(group = arm), fun = mean, geom = "line", linewidth = 1.1, color = "black") +
  stat_summary(aes(group = arm), fun.data = mean_cl_normal, geom = "pointrange", size = 0.5, color = "black") +
  facet_wrap(~ arm) +
  scale_color_manual(values = c("Aerobic" = "#0072B2", "Resistance" = "#D55E00"), guide = "none") +
  labs(title = "A. Immune Composition: DNAm-NLR & Treg", subtitle = "GSE213363 paired (n=51) vs GSE80468 (n=60)", x = NULL, y = "DNAm-NLR (Neu / Lymph)") +
  theme_pub

pA_nlr_804 <- ggplot(dfA_804, aes(x = group_label, y = DNAm_NLR, fill = group_label)) +
  geom_boxplot(width = 0.5, alpha = 0.65, outlier.shape = NA, color = "black") +
  geom_jitter(width = 0.14, size = 1.2, alpha = 0.65, color = "black") +
  scale_fill_manual(values = c("Control" = "#999999", "PCOS" = "#CC79A7"), guide = "none") +
  labs(title = " ", subtitle = "GSE80468 (n=60)", x = NULL, y = NULL) +
  theme_pub

pA_treg_213 <- ggplot(dfA_213, aes(x = factor(timepoint, levels = c("Pre", "Post")), y = Treg * 100, group = subject_id, color = arm)) +
  geom_line(alpha = 0.35, linewidth = 0.45) +
  geom_point(alpha = 0.55, size = 1.4) +
  stat_summary(aes(group = arm), fun = mean, geom = "line", linewidth = 1.1, color = "black") +
  stat_summary(aes(group = arm), fun.data = mean_cl_normal, geom = "pointrange", size = 0.5, color = "black") +
  facet_wrap(~ arm) +
  scale_color_manual(values = c("Aerobic" = "#0072B2", "Resistance" = "#D55E00"), guide = "none") +
  labs(subtitle = "Treg Time x Arm: p = 0.0029, q = 0.0495", x = "Timepoint", y = "Treg Fraction (%)") +
  theme_pub

pA_treg_804 <- ggplot(dfA_804, aes(x = group_label, y = Treg * 100, fill = group_label)) +
  geom_boxplot(width = 0.5, alpha = 0.65, outlier.shape = NA, color = "black") +
  geom_jitter(width = 0.14, size = 1.2, alpha = 0.65, color = "black") +
  scale_fill_manual(values = c("Control" = "#999999", "PCOS" = "#CC79A7"), guide = "none") +
  labs(subtitle = "GSE80468", x = "Group", y = NULL) +
  theme_pub

panelA <- ((pA_nlr_213 | pA_nlr_804) + plot_layout(widths = c(2.1, 1))) /
          ((pA_treg_213 | pA_treg_804) + plot_layout(widths = c(2.1, 1)))

# ==============================================================================
# PANEL B: DunedinPACE Paired Spaghetti + Marginal Means + GSE80468 Reference
# ==============================================================================
pace_213_p <- ggplot(b213, aes(x = factor(timepoint, levels = c("Pre", "Post")), y = DunedinPACE, group = subject_id, color = arm)) +
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "gray45", linewidth = 0.5) +
  geom_line(alpha = 0.35, linewidth = 0.5) +
  geom_point(alpha = 0.6, size = 1.6) +
  stat_summary(aes(group = arm), fun = mean, geom = "line", linewidth = 1.2, color = "black") +
  stat_summary(aes(group = arm), fun.data = mean_cl_normal, geom = "pointrange", size = 0.6, color = "black") +
  facet_wrap(~ arm) +
  scale_color_manual(values = c("Aerobic" = "#0072B2", "Resistance" = "#D55E00"), guide = "none") +
  coord_cartesian(ylim = c(0.68, 1.25)) +
  labs(
    title = "B. Epigenetic Pace of Aging (DunedinPACE)",
    subtitle = "Main effect: beta = -0.014 (95% CI -0.032 to 0.005), p = 0.143, q = 0.412",
    x = "Timepoint (16-Week Supervised Training)",
    y = "DunedinPACE (Biological Years / Chronological Year)"
  ) +
  theme_pub

pace_804_p <- ggplot(b804, aes(x = factor(diagnosis, levels = c("Control", "PCOS")), y = DunedinPACE, fill = diagnosis)) +
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "gray45", linewidth = 0.5) +
  geom_boxplot(width = 0.5, alpha = 0.65, outlier.shape = NA, color = "black") +
  geom_jitter(width = 0.14, size = 1.4, alpha = 0.65, color = "black") +
  scale_fill_manual(values = c("Control" = "#999999", "PCOS" = "#CC79A7"), guide = "none") +
  coord_cartesian(ylim = c(0.68, 1.25)) +
  labs(title = " ", subtitle = "GSE80468 (p = 0.907)", x = "Group", y = NULL) +
  theme_pub

panelB <- (pace_213_p | pace_804_p) + plot_layout(widths = c(2.1, 1))

# ==============================================================================
# PANEL C: Forest Plot of Standardized Effects (Unadjusted vs 12-Cell-PC-Adjusted)
# ==============================================================================
dfC <- m213 %>%
  filter(panel == "primary", model %in% c("LMM_main_unadj", "LMM_main_cellPC_adj")) %>%
  mutate(
    label = pretty_names[biomarker],
    Model = ifelse(model == "LMM_main_unadj", "Unadjusted (slide-controlled)", "12-Cell-PC adjusted")
  )
ordC <- dfC %>% filter(model == "LMM_main_unadj") %>% arrange(beta_std) %>% pull(label)
dfC$label <- factor(dfC$label, levels = ordC)

panelC <- ggplot(dfC, aes(x = beta_std, y = label, color = Model, shape = Model)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = ci_low_std, xmax = ci_high_std), height = 0.25, position = position_dodge(width = 0.55), linewidth = 0.55) +
  geom_point(size = 2.2, position = position_dodge(width = 0.55)) +
  scale_color_manual(values = c("Unadjusted (slide-controlled)" = "#0072B2", "12-Cell-PC adjusted" = "#D55E00")) +
  labs(
    title = "C. Standardized Exercise Effects Across 19 Biomarkers (GSE213363, n=51)",
    subtitle = "All 19 primary biomarkers null after BH FDR (min q = 0.399 unadj; min q = 0.379 cell-adj)",
    x = "Standardized Post vs Pre Effect (Baseline SD Units, 95% CI)",
    y = NULL
  ) +
  theme_pub +
  theme(legend.position = "bottom", legend.title = element_blank())

# ==============================================================================
# PANEL D: Cross-Cohort Reversal Quadrant Scatter
# ==============================================================================
dfD <- conc %>% filter(comparison == "primary51_unadjusted") %>%
  mutate(
    label = pretty_names[biomarker],
    quad = ifelse(reversed, "Opposite direction (Reversal Q2/Q4)", "Same direction (Q1/Q3)")
  )
cs1 <- conc_sum %>% filter(comparison == "primary51_unadjusted")

panelD <- ggplot(dfD, aes(x = beta_std_pcos, y = beta_std_ex, color = quad)) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = 0, ymax = Inf, fill = "#E6F5E9", alpha = 0.45) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = 0, fill = "#E6F5E9", alpha = 0.45) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.5) +
  geom_point(size = 2.5) +
  geom_text_repel(aes(label = label), size = 2.7, color = "black", max.overlaps = 20, box.padding = 0.35, segment.color = "gray55", segment.size = 0.3) +
  scale_color_manual(values = c("Opposite direction (Reversal Q2/Q4)" = "#009E73", "Same direction (Q1/Q3)" = "#CC79A7")) +
  labs(
    title = "D. Cross-Cohort Reversal Test (GSE80468 vs GSE213363)",
    subtitle = sprintf("Reversed: %d/%d (%.1f%%, binom p=%.2f) | Pearson r=%.2f (p=%.2f), Spearman rho=%.2f",
                       cs1$n_reversed, cs1$n_biomarkers, cs1$pct_reversed, cs1$binom_p, cs1$pearson_r, cs1$pearson_p, cs1$spearman_rho),
    x = "GSE80468: PCOS vs Control (Std. Beta, Slide-Adjusted)",
    y = "GSE213363: Post vs Pre Exercise (Std. Beta)"
  ) +
  theme_pub +
  theme(legend.position = "bottom", legend.title = element_blank())

# Save individual panels (PNG 300 dpi + PDF)
ggsave("figures/Figure1A_immune_remodeling.png", panelA, width = 7.5, height = 5.5, dpi = 300, bg = "white")
ggsave("figures/Figure1A_immune_remodeling.pdf", panelA, width = 7.5, height = 5.5, bg = "white")
ggsave("figures/Figure1B_DunedinPACE.png", panelB, width = 7.5, height = 4.5, dpi = 300, bg = "white")
ggsave("figures/Figure1B_DunedinPACE.pdf", panelB, width = 7.5, height = 4.5, bg = "white")
ggsave("figures/Figure1C_EpiScores_forest.png", panelC, width = 7.5, height = 6.5, dpi = 300, bg = "white")
ggsave("figures/Figure1C_EpiScores_forest.pdf", panelC, width = 7.5, height = 6.5, bg = "white")
ggsave("figures/Figure1D_cross_cohort_reversal.png", panelD, width = 7.0, height = 6.0, dpi = 300, bg = "white")
ggsave("figures/Figure1D_cross_cohort_reversal.pdf", panelD, width = 7.0, height = 6.0, bg = "white")

# Combined 4-panel Figure 1
fig1 <- (panelA | panelB) / (panelC | panelD) + plot_layout(heights = c(1, 1.15))
ggsave("figures/Figure1_combined_4panel.png", fig1, width = 15, height = 12.5, dpi = 300, bg = "white")
ggsave("figures/Figure1_combined_4panel.pdf", fig1, width = 15, height = 12.5, bg = "white")

# ==============================================================================
# SUPPLEMENTARY FIGURE S1: Data-Integrity Audit (GSE213363 SNP Pairs + GSE80468 Slide/EWAS Collapse)
# ==============================================================================
snp_plot_df <- snp_pairs %>%
  mutate(status = case_when(
    within_pair_cor < 0.90 ~ "Mismatched pair (S10, S11, S22)",
    subject_id %in% c("S18", "S35", "S19", "S33", "S28", "S31") ~ "Cross-arm identical genotype (3 pairs)",
    TRUE ~ "Verified unique pair (n=47)"
  ))

pS1A <- ggplot(snp_plot_df, aes(x = within_pair_cor, y = max_nonpair_cor, color = status)) +
  geom_vline(xintercept = 0.90, linetype = "dashed", color = "gray45") +
  geom_hline(yintercept = 0.80, linetype = "dashed", color = "gray45") +
  geom_point(size = 2.6, alpha = 0.85) +
  geom_text_repel(data = snp_plot_df %>% filter(status != "Verified unique pair (n=47)"),
                  aes(label = paste0(subject_id, " (", substr(arm, 1, 3), ")")),
                  size = 3, color = "black", max.overlaps = 15) +
  scale_color_manual(values = c("Verified unique pair (n=47)" = "#0072B2",
                                "Cross-arm identical genotype (3 pairs)" = "#E69F00",
                                "Mismatched pair (S10, S11, S22)" = "#D55E00")) +
  labs(
    title = "A. GSE213363 59-SNP Identity Audit (56 Labelled Pairs)",
    subtitle = "3 Resistance pairs fail genotype match; 3 pairs are genetically identical across arms",
    x = "Within-Labelled-Pair SNP Correlation (r)",
    y = "Maximum Non-Pair SNP Correlation (r)"
  ) +
  theme_pub +
  theme(legend.position = "bottom", legend.title = element_blank())

ewas_plot_df <- ewas_sum %>%
  mutate(model_label = factor(model,
    levels = c("naive_no_slide", "naive_cell_PC_adjusted", "unadjusted_slide", "cell_PC_adjusted_slide", "cell_11_adjusted_slide"),
    labels = c("Naive\n(No Slide)", "Naive +\nCell PCs", "Slide\nAdjusted", "Slide +\nCell PCs", "Slide +\n11 Cells")))

pS1B <- ggplot(ewas_plot_df, aes(x = model_label, y = n_fdr05, fill = n_fdr05 > 0)) +
  geom_col(width = 0.6, color = "black") +
  geom_text(aes(label = paste0(n_fdr05, "\n(lambda=", sprintf("%.2f", lambda), ")")), vjust = -0.25, size = 3.2, color = "black") +
  scale_fill_manual(values = c("TRUE" = "#D55E00", "FALSE" = "#0072B2"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
  labs(
    title = "B. GSE80468 EWAS Audit: Slide Confounding Collapse",
    subtitle = "3 of 5 BeadChips hold 100% single-diagnosis samples; adjusting for slide removes all DMPs",
    x = "EWAS Model Specification (456,592 Autosomal Probes)",
    y = "Significant DMPs (BH FDR < 0.05)"
  ) +
  theme_pub

figS1 <- pS1A | pS1B
ggsave("figures/FigureS1_audit_SNP_and_EWAS.png", figS1, width = 13.5, height = 5.8, dpi = 300, bg = "white")
ggsave("figures/FigureS1_audit_SNP_and_EWAS.pdf", figS1, width = 13.5, height = 5.8, bg = "white")
cat("=== DONE 04_make_figures.R ===\n")
