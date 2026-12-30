#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

out_dir <- "field_audit/figures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Restrained publication theme (white background, pure black text, crisp rules)
pub_theme <- function(base_size = 10.5) {
  theme_minimal(base_size = base_size) +
    theme(
      text = element_text(color = "#000000"),
      axis.text = element_text(color = "#000000", size = base_size - 0.5),
      axis.title = element_text(color = "#000000", face = "bold", size = base_size),
      plot.title = element_text(color = "#000000", face = "bold", size = base_size + 1, hjust = 0),
      plot.subtitle = element_text(color = "#333333", size = base_size - 1, hjust = 0),
      strip.text = element_text(color = "#000000", face = "bold", size = base_size - 0.5),
      legend.title = element_text(color = "#000000", face = "bold", size = base_size - 0.5),
      legend.text = element_text(color = "#000000", size = base_size - 0.5),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#E6E6E6", linewidth = 0.35),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      plot.margin = margin(8, 10, 8, 8)
    )
}

col_ctrl <- "#2B5B84"
col_pcos <- "#B84A39"
col_naive <- "#B84A39"
col_adj   <- "#2B5B84"
col_grey  <- "#6E6E6E"

save_fig <- function(p, stem, w, h) {
  ggsave(file.path(out_dir, paste0(stem, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), p, width = w, height = h, device = cairo_pdf, bg = "white")
  cat("Saved:", stem, "\n")
}

# ==============================================================================
# FIGURE 1: Slide-by-Diagnosis BeadChip Well Layouts (GSE80468 & E-MTAB-6672)
# ==============================================================================
qc804 <- fread("results/qc_GSE80468.csv")
qc804[, row_idx := as.integer(sub("R0([1-6])C0[1-2]", "\\1", sentrix_pos))]
qc804[, col_idx := as.integer(sub("R0[1-6]C0([1-2])", "\\1", sentrix_pos))]
s804_ord <- qc804[, .(n_pcos = sum(diagnosis == "PCOS"), n_ctrl = sum(diagnosis == "Control")), by = sentrix_id][order(n_pcos, sentrix_id)]
s804_ord[, slide_lbl := paste0(sentrix_id, "\n(", n_pcos, " PCOS / ", n_ctrl, " Ctrl)")]
qc804 <- merge(qc804, s804_ord[, .(sentrix_id, slide_lbl)], by = "sentrix_id")
qc804[, slide_lbl := factor(slide_lbl, levels = s804_ord$slide_lbl)]
qc804[, diagnosis := factor(diagnosis, levels = c("Control", "PCOS"))]

p1a <- ggplot(qc804, aes(x = factor(col_idx), y = factor(row_idx, levels = 6:1), fill = diagnosis)) +
  geom_tile(color = "white", linewidth = 0.9, width = 0.92, height = 0.88) +
  facet_wrap(~ slide_lbl, nrow = 1) +
  scale_fill_manual(values = c("Control" = col_ctrl, "PCOS" = col_pcos), name = "Diagnosis") +
  labs(
    title = "A. GSE80468 (Whole Blood, 450K, n = 60)",
    subtitle = "3 of 5 slides single-diagnosis | Fisher p = 9.88e-12, Cramer's V = 0.863",
    x = "BeadChip Column", y = "BeadChip Row"
  ) +
  pub_theme(10) +
  theme(panel.grid = element_blank(), legend.position = "none",
        strip.background = element_rect(fill = "#F4F4F4", color = "#CCCCCC", linewidth = 0.4))

qc667 <- fread("field_audit/results/qc_EMTAB6672.csv")
qc667[, row_idx := as.integer(sub("R0([1-8])C01", "\\1", array_pos))]
s667_ord <- qc667[, .(n_pcos = sum(diagnosis == "PCOS"), n_ctrl = sum(diagnosis == "Control")), by = slide][order(n_pcos, slide)]
s667_ord[, slide_lbl := paste0(slide, "\n(", n_pcos, " PCOS / ", n_ctrl, " Ctrl)")]
qc667 <- merge(qc667, s667_ord[, .(slide, slide_lbl)], by = "slide")
qc667[, slide_lbl := factor(slide_lbl, levels = s667_ord$slide_lbl)]
qc667[, diagnosis := factor(diagnosis, levels = c("Control", "PCOS"))]

p1b <- ggplot(qc667, aes(x = factor(1), y = factor(row_idx, levels = 8:1), fill = diagnosis)) +
  geom_tile(color = "white", linewidth = 0.9, width = 0.55, height = 0.88) +
  facet_wrap(~ slide_lbl, nrow = 1) +
  scale_fill_manual(values = c("Control" = col_ctrl, "PCOS" = col_pcos), name = "Diagnosis") +
  labs(
    title = "B. E-MTAB-6672 (Granulosa Lutein Cells, EPIC, n = 32)",
    subtitle = "4 of 4 slides single-diagnosis (complete aliasing) | Fisher p = 9.98e-9, Cramer's V = 1.000",
    x = "BeadChip Column", y = "BeadChip Row"
  ) +
  pub_theme(10) +
  theme(panel.grid = element_blank(), legend.position = "bottom",
        strip.background = element_rect(fill = "#F4F4F4", color = "#CCCCCC", linewidth = 0.4))

fig1 <- p1a / p1b + plot_layout(heights = c(1, 1.15))
save_fig(fig1, "Fig1_slide_layouts", 8.2, 6.2)

# ==============================================================================
# FIGURE 2: Naive vs. Slide-Adjusted DMP Counts and Genomic Inflation (Lambda)
# ==============================================================================
ewas_df <- data.frame(
  cohort = factor(
    rep(c("GSE80468\n(Blood, Case-Ctrl)",
          "E-MTAB-6672\n(Granulosa, Case-Ctrl)",
          "E-MTAB-3777\n(Adipose, Case-Ctrl)",
          "GSE213363\n(Blood, Baseline Arm)"), each = 2),
    levels = c("GSE80468\n(Blood, Case-Ctrl)",
               "E-MTAB-6672\n(Granulosa, Case-Ctrl)",
               "E-MTAB-3777\n(Adipose, Case-Ctrl)",
               "GSE213363\n(Blood, Baseline Arm)")
  ),
  model = factor(rep(c("Naive (unadjusted)", "Slide / batch adjusted"), 4),
                 levels = c("Naive (unadjusted)", "Slide / batch adjusted")),
  dmps = c(3550, 0, 6067, NA, 0, 0, 358079, 12),
  dmp_label = c("3,550", "0", "6,067", "Inestimable\n(0 df)", "0", "0", "358,079", "12"),
  lambda = c(1.700, 1.119, 1.480, 1.674, 0.699, 0.722, NA, NA),
  lam_label = c("1.70", "1.12", "1.48", "1.67*", "0.70", "0.72", "", "")
)

p2a <- ggplot(ewas_df, aes(x = cohort, y = ifelse(is.na(dmps), 0, log10(dmps + 1)), fill = model)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.62, color = "black", linewidth = 0.25) +
  geom_text(aes(label = dmp_label, y = ifelse(is.na(dmps), 0.12, log10(dmps + 1) + 0.18)),
            position = position_dodge(width = 0.72), size = 2.9, vjust = 0, fontface = "bold", color = "#000000") +
  scale_fill_manual(values = c("Naive (unadjusted)" = col_naive, "Slide / batch adjusted" = col_adj), name = "EWAS Model") +
  scale_y_continuous(limits = c(0, 6.45), breaks = 0:6,
                     labels = c("0", "10", "100", "1,000", "10,000", "100,000", "1,000,000")) +
  labs(title = "A. Significant DMPs (FDR < 0.05)", x = NULL, y = "DMP Count (log10 scale)") +
  pub_theme(10) +
  theme(legend.position = "bottom", axis.text.x = element_text(size = 8.8))

lam_df <- ewas_df[!is.na(ewas_df$lambda), ]
lam_df$model_lbl <- ifelse(lam_df$cohort == "E-MTAB-6672\n(Granulosa, Case-Ctrl)" & lam_df$model == "Slide / batch adjusted",
                           "Within-Control pure slide*", as.character(lam_df$model))
lam_df$model_lbl <- factor(lam_df$model_lbl,
                           levels = c("Naive (unadjusted)", "Slide / batch adjusted", "Within-Control pure slide*"))

p2b <- ggplot(lam_df, aes(x = cohort, y = lambda, fill = model_lbl)) +
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "#444444", linewidth = 0.5) +
  geom_col(position = position_dodge(width = 0.72), width = 0.62, color = "black", linewidth = 0.25) +
  geom_text(aes(label = lam_label, y = lambda + 0.05),
            position = position_dodge(width = 0.72), size = 3.0, vjust = 0, fontface = "bold", color = "#000000") +
  scale_fill_manual(values = c("Naive (unadjusted)" = col_naive,
                               "Slide / batch adjusted" = col_adj,
                               "Within-Control pure slide*" = "#8C6D46"),
                    name = "Inflation Model") +
  scale_y_continuous(limits = c(0, 2.05), breaks = seq(0, 2.0, 0.5)) +
  labs(title = "B. Genomic Inflation Factor (lambda)",
       subtitle = "*E-MTAB-6672 slide-adjusted model is inestimable; brown bar shows pure slide-vs-slide within Controls (n = 16)",
       x = NULL, y = "Genomic Inflation (lambda)") +
  pub_theme(10) +
  theme(legend.position = "bottom", axis.text.x = element_text(size = 8.8),
        plot.subtitle = element_text(size = 8.0))

fig2 <- p2a + p2b + plot_layout(widths = c(1.15, 1))
save_fig(fig2, "Fig2_ewas_confounding_collapse", 9.0, 4.7)

# ==============================================================================
# FIGURE 3: Zeng et al. (2022) 3-CpG Blood Classifier AUC Collapse (GSE80468)
# ==============================================================================
auc_df <- data.frame(
  step = factor(
    c("Published apparent AUC\n(Zeng et al., 2022; n = 60)",
      "Reproduced naive apparent\n(GSE80468 full; n = 60)",
      "Naive 5-fold cross-validation\n(GSE80468 full; n = 60)",
      "Mixed-slide apparent\n(slide-residualized; n = 24)",
      "Mixed-slide LOOCV\n(slide-residualized; n = 24)"),
    levels = rev(c("Published apparent AUC\n(Zeng et al., 2022; n = 60)",
                   "Reproduced naive apparent\n(GSE80468 full; n = 60)",
                   "Naive 5-fold cross-validation\n(GSE80468 full; n = 60)",
                   "Mixed-slide apparent\n(slide-residualized; n = 24)",
                   "Mixed-slide LOOCV\n(slide-residualized; n = 24)"))
  ),
  auc = c(0.8378, 0.8589, 0.8122, 0.7315, 0.5741),
  cat = factor(c("Confounded", "Confounded", "Confounded", "Slide-controlled", "Slide-controlled"),
               levels = c("Confounded", "Slide-controlled"))
)

fig3 <- ggplot(auc_df, aes(x = auc, y = step, fill = cat)) +
  geom_vline(xintercept = 0.50, linetype = "dashed", color = "#555555", linewidth = 0.55) +
  geom_col(width = 0.58, color = "black", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.3f", auc), x = auc + 0.015),
            hjust = 0, fontface = "bold", size = 3.4, color = "#000000") +
  annotate("text", x = 0.508, y = 0.65, label = "Chance (0.50)", hjust = 0, size = 3.0, color = "#444444", fontface = "italic") +
  annotate("text", x = 0.585, y = 1.0, label = "  LRT over slide: p = 0.132", hjust = -0.35, size = 3.0, color = "#2B5B84", fontface = "italic") +
  scale_fill_manual(values = c("Confounded" = col_naive, "Slide-controlled" = col_adj), name = "Evaluation Regime") +
  scale_x_continuous(limits = c(0, 1.02), breaks = seq(0, 1.0, 0.2)) +
  labs(
    title = "Diagnostic AUC Collapse of the Zeng et al. (2022) 3-CpG Blood Classifier in GSE80468",
    subtitle = "Evaluated on cg23464743 (HLA-DQB1), cg06834912 (FOXF1), and cg00103771 (HLA-DRB6)",
    x = "Area Under the ROC Curve (AUC)", y = NULL
  ) +
  pub_theme(10.5) +
  theme(legend.position = "bottom")

save_fig(fig3, "Fig3_zeng2022_auc_collapse", 7.8, 4.4)

# ==============================================================================
# FIGURE 4: Published GSE80468 Biomarker CpG Replication (Naive vs Slide+Cell)
# ==============================================================================
rep_dt <- fread("field_audit/results/signature_replication_full.csv")
rep_sub <- rep_dt[grepl("Xie|Han", source)]
snp_map <- c(
  "cg23464743" = " [SNP: rs28746809, MAF 0.20]",
  "cg00103771" = " [SNP: rs188025743, MAF 0.02]",
  "cg22572614" = " [SNP: rs75278014, MAF 0.03]"
)
rep_sub[, snp_tag := ifelse(cpg %in% names(snp_map), snp_map[cpg], "")]
rep_sub[, study := ifelse(grepl("Xie", source), "Zeng et al. (2022)\n3-CpG Classifier", "Han et al. (2026)\n7 PANoptosis CpGs")]
rep_sub[, label := paste0(cpg, " (", gene, ")", snp_tag)]
rep_sub <- rep_sub[order(study, gse80468_p_naive)]
rep_sub[, label := factor(label, levels = rev(label))]

rep_long <- rbind(
  rep_sub[, .(label, study, model = "Naive (unadjusted)", neglogp = -log10(gse80468_p_naive), pval = gse80468_p_naive)],
  rep_sub[, .(label, study, model = "Slide + leukocyte adjusted", neglogp = -log10(gse80468_p_slide_cell), pval = gse80468_p_slide_cell)]
)
rep_long[, model := factor(model, levels = c("Naive (unadjusted)", "Slide + leukocyte adjusted"))]

fig4 <- ggplot(rep_long, aes(x = neglogp, y = label)) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "#444444", linewidth = 0.5) +
  geom_line(aes(group = label), color = "#999999", linewidth = 0.6) +
  geom_point(aes(color = model, shape = model), size = 3.2) +
  facet_grid(study ~ ., scales = "free_y", space = "free_y") +
  scale_color_manual(values = c("Naive (unadjusted)" = col_naive, "Slide + leukocyte adjusted" = col_adj), name = "GSE80468 Model") +
  scale_shape_manual(values = c("Naive (unadjusted)" = 16, "Slide + leukocyte adjusted" = 17), name = "GSE80468 Model") +
  scale_x_continuous(limits = c(0, 4.6), breaks = 0:4) +
  annotate("text", x = -log10(0.05) + 0.08, y = 0.7, label = "p = 0.05", hjust = 0, size = 2.8, color = "#444444", fontface = "italic") +
  labs(
    title = "Attenuation of Published GSE80468 Biomarker CpGs After Slide and Leukocyte Adjustment",
    subtitle = "0 of 10 published CpGs remain nominally significant (p < 0.05) in the slide + 11-cell-type model",
    x = expression(-log[10](italic(p))), y = NULL
  ) +
  pub_theme(10) +
  theme(legend.position = "bottom",
        strip.background = element_rect(fill = "#F4F4F4", color = "#CCCCCC", linewidth = 0.4),
        axis.text.y = element_text(size = 8.6))

save_fig(fig4, "Fig4_published_cpg_replication", 8.2, 5.1)

# ==============================================================================
# FIGURE 5: GSE213363 59-SNP Sample Identity Audit + Slide 203219650139 Zoom
# ==============================================================================
snp_pairs <- fread("results/snp_pair_check_GSE213363.csv")
# Check exact column names dynamically
cat("snp_pair_check cols:", paste(names(snp_pairs), collapse = ", "), "\n")
r_col <- names(snp_pairs)[grepl("cor|snp_r|^r$", names(snp_pairs), ignore.case = TRUE)][1]
id_col <- names(snp_pairs)[grepl("subject", names(snp_pairs), ignore.case = TRUE)][1]

snp_pairs[, status := "Verified pair (n = 51)"]
snp_pairs[get(id_col) %in% c("S1", "S12"), status := "Failed QC (S1, S12)"]
snp_pairs[get(id_col) %in% c("S10", "S11", "S22"), status := "Mismatched pair (S10, S11, S22)"]
snp_pairs[, status := factor(status, levels = c("Verified pair (n = 51)", "Failed QC (S1, S12)", "Mismatched pair (S10, S11, S22)"))]
snp_pairs <- snp_pairs[order(get(r_col))]
snp_pairs[, rank_idx := seq_len(.N)]

p5a <- ggplot(snp_pairs, aes(x = rank_idx, y = get(r_col), color = status, shape = status)) +
  geom_hline(yintercept = 0.90, linetype = "dashed", color = "#444444", linewidth = 0.5) +
  geom_point(size = 2.6) +
  geom_text(data = snp_pairs[get(id_col) %in% c("S10", "S11", "S22", "S1", "S12")],
            aes(label = paste0(get(id_col), " (r=", sprintf("%.2f", get(r_col)), ")")),
            nudge_x = 4.5, nudge_y = c(0.02, -0.04, 0.03, -0.05, -0.10)[seq_len(sum(snp_pairs[[id_col]] %in% c("S10", "S11", "S22", "S1", "S12")))],
            size = 2.8, hjust = 0, show.legend = FALSE, fontface = "bold") +
  scale_color_manual(values = c("Verified pair (n = 51)" = col_adj,
                                "Failed QC (S1, S12)" = "#B8860B",
                                "Mismatched pair (S10, S11, S22)" = col_naive), name = NULL) +
  scale_shape_manual(values = c("Verified pair (n = 51)" = 16, "Failed QC (S1, S12)" = 15, "Mismatched pair (S10, S11, S22)" = 17), name = NULL) +
  scale_y_continuous(limits = c(-0.22, 1.05), breaks = seq(-0.2, 1.0, 0.2)) +
  labs(title = "A. Within-Participant Pre/Post 59-SNP Correlation (n = 56 pairs)",
       subtitle = "3 mismatched pairs (r <= 0.41) + 2 QC-failed pairs (S1 r=0.95, S12 r=0.92)",
       x = "Participant Pair Rank (sorted by r)", y = "59-SNP Pearson Correlation (r)") +
  pub_theme(9.8) +
  theme(legend.position = "bottom")

# Panel B: 8x8 correlation zoom on Slide 203219650139 from saved high-cor or raw IDATs
# Compute exact 8x8 SNP correlation matrix on slide 203219650139 directly via minfi (only 8 IDATs, takes ~2 seconds!)
suppressPackageStartupMessages(library(minfi))
qc213 <- fread("results/qc_GSE213363.csv")
sl_sub <- qc213[sentrix_id == "203219650139"][order(sentrix_pos)]
rg_sl <- read.metharray(sl_sub$Basename, verbose = FALSE)
snp_sl <- getSnpBeta(rg_sl)
cor_sl <- cor(snp_sl, use = "pairwise.complete.obs")
sl_lbls <- paste0(sl_sub$subject_id, " ", sl_sub$timepoint, "\n(", sub("GSM", "", sl_sub$gsm), ")")
rownames(cor_sl) <- sl_lbls
colnames(cor_sl) <- sl_lbls
cor_df <- as.data.frame(as.table(cor_sl))
names(cor_df) <- c("Sample1", "Sample2", "r")
cor_df$Sample1 <- factor(cor_df$Sample1, levels = sl_lbls)
cor_df$Sample2 <- factor(cor_df$Sample2, levels = rev(sl_lbls))

p5b <- ggplot(cor_df, aes(x = Sample1, y = Sample2, fill = r)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", r), color = ifelse(r > 0.65, "white", "black")), size = 2.5, show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_gradient2(low = "#2B5B84", mid = "#F7F7F7", high = "#B84A39", midpoint = 0.35, limits = c(-0.2, 1.0), name = "SNP r") +
  labs(title = "B. Slide 203219650139 Zoom (Duplicate Well Error)",
       subtitle = "GSM6581055 (S10 Post) & GSM6581057 (S11 Post) are identical (r = 0.995)",
       x = NULL, y = NULL) +
  pub_theme(9.5) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 7.5),
        axis.text.y = element_text(size = 7.5),
        panel.grid = element_blank(), legend.position = "right")

fig5 <- p5a + p5b + plot_layout(widths = c(1.05, 1))
save_fig(fig5, "Fig5_gse213363_snp_identity", 9.4, 4.7)

# ==============================================================================
# FIGURE 6: DunedinPACE Exercise Sensitivity Forest Plot (n = 56, 51, 45)
# ==============================================================================
lmm <- fread("results/models_GSE213363_LMM_all_cohorts.csv")
dp_sub <- lmm[biomarker == "DunedinPACE" & model %in% c("LMM_main_unadj", "LMM_main_cellPC_adj")]
dp_sub[, cohort_lbl := ifelse(grepl("56", cohort), "As-labelled full cohort (n = 56)",
                       ifelse(grepl("51", cohort), "Verified-pair primary cohort (n = 51)",
                              "Strict unique-participant cohort (n = 45)"))]
dp_sub[, cohort_lbl := factor(cohort_lbl, levels = rev(c(
  "As-labelled full cohort (n = 56)",
  "Verified-pair primary cohort (n = 51)",
  "Strict unique-participant cohort (n = 45)"
)))]
dp_sub[, model_lbl := ifelse(model == "LMM_main_unadj", "Primary paired LMM", "Leukocyte-PC adjusted LMM")]
dp_sub[, model_lbl := factor(model_lbl, levels = c("Primary paired LMM", "Leukocyte-PC adjusted LMM"))]
dp_sub[, lbl_txt := sprintf("%.4f [%.4f, %.4f], p = %.3f", beta_raw, ci_low_raw, ci_high_raw, p_value)]

fig6 <- ggplot(dp_sub, aes(x = beta_raw, y = cohort_lbl, color = model_lbl, shape = model_lbl)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#444444", linewidth = 0.55) +
  geom_errorbarh(aes(xmin = ci_low_raw, xmax = ci_high_raw), height = 0.16, linewidth = 0.8,
                 position = position_dodge(width = 0.48)) +
  geom_point(size = 3.1, position = position_dodge(width = 0.48)) +
  geom_text(aes(label = lbl_txt, x = 0.016), hjust = 0, size = 3.0, color = "#000000",
            position = position_dodge(width = 0.48), show.legend = FALSE) +
  scale_color_manual(values = c("Primary paired LMM" = col_adj, "Leukocyte-PC adjusted LMM" = col_naive), name = "Model") +
  scale_shape_manual(values = c("Primary paired LMM" = 16, "Leukocyte-PC adjusted LMM" = 17), name = "Model") +
  scale_x_continuous(limits = c(-0.038, 0.062), breaks = seq(-0.03, 0.02, 0.01)) +
  labs(
    title = "DunedinPACE Change After 16-Week Exercise Training in GSE213363",
    subtitle = "Primary and leukocyte-adjusted linear mixed models across sensitivity cohorts (all 95% CIs cross zero)",
    x = "Post vs. Pre DunedinPACE Change (pace-of-aging units)", y = NULL
  ) +
  pub_theme(10) +
  theme(legend.position = "bottom")

save_fig(fig6, "Fig6_dunedinpace_forest", 8.6, 3.8)
