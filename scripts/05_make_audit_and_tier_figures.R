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
  library(EpiDISH)
  library(DunedinPACE)
  library(limma)
  library(lme4)
  library(lmerTest)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

fig_dir <- "figures"
res_dir <- "results"

# Save authoritative sessionInfo.txt
capture.output(sessionInfo(), file = file.path(res_dir, "sessionInfo.txt"))

# Base publication theme (clean, high-contrast, no em/en dashes)
theme_pub <- theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "#F2F2F2", colour = "#444444", linewidth = 0.5),
    strip.text = element_text(face = "bold", size = 9, colour = "black"),
    plot.title = element_text(face = "bold", size = 11, colour = "black"),
    plot.subtitle = element_text(size = 9, colour = "#333333"),
    axis.title = element_text(face = "bold", size = 9.5, colour = "black"),
    axis.text = element_text(size = 8.5, colour = "black"),
    legend.title = element_text(face = "bold", size = 9),
    legend.text = element_text(size = 8.5)
  )

# ==============================================================================
# FIGURE 1: GSE80468 BeadChip Physical Layout Schematic (5 slides x 6x2 wells)
# ==============================================================================
cat("=== Generating Figure 1: GSE80468 BeadChip Layout Schematic ===\n")
qc804 <- fread(file.path(res_dir, "qc_GSE80468.csv"))
qc804 <- qc804 %>%
  mutate(
    row_num = as.integer(sub("R0?([0-9]+)C.*", "\\1", sentrix_pos)),
    col_num = as.integer(sub("R0?[0-9]+C0?([0-9]+)", "\\1", sentrix_pos)),
    sentrix_id = as.character(sentrix_id),
    diagnosis = factor(diagnosis, levels = c("Control", "PCOS"))
  )

slide_order <- c("9969489068", "9969489088", "9980092021", "9969489128", "9980092057")
slide_counts <- qc804 %>%
  group_by(sentrix_id) %>%
  summarise(
    n_ctrl = sum(diagnosis == "Control"),
    n_pcos = sum(diagnosis == "PCOS"),
    .groups = "drop"
  ) %>%
  mutate(
    status = case_when(
      n_pcos == 0 ~ "100% Control",
      n_ctrl == 0 ~ "100% PCOS",
      n_pcos == 1 ~ "11:1 Skewed",
      TRUE ~ "Balanced (7:5)"
    ),
    slide_label = sprintf("Slide %s\n%d Ctrl / %d PCOS\n[%s]", sentrix_id, n_ctrl, n_pcos, status)
  )

qc804 <- qc804 %>%
  left_join(slide_counts, by = "sentrix_id") %>%
  mutate(
    slide_label = factor(slide_label, levels = slide_counts$slide_label[match(slide_order, slide_counts$sentrix_id)]),
    short_id = sub("^GSM", "", gsm),
    col_lab = paste0("C0", col_num),
    row_lab = paste0("R0", row_num)
  )

p_fig1 <- ggplot(qc804, aes(x = factor(col_lab, levels = c("C01", "C02")),
                            y = factor(row_lab, levels = rev(paste0("R0", 1:6))),
                            fill = diagnosis)) +
  geom_tile(colour = "white", linewidth = 1.2, width = 0.92, height = 0.88) +
  geom_text(aes(label = paste0(sentrix_pos, "\n", ifelse(diagnosis == "Control", "Ctrl", "PCOS"))),
            size = 2.5, fontface = "bold", colour = "black", lineheight = 0.95) +
  facet_wrap(~ slide_label, nrow = 1) +
  scale_fill_manual(values = c("Control" = "#9ECAE1", "PCOS" = "#F4A582"), name = "Diagnosis") +
  labs(
    title = "GSE80468 Illumina 450K BeadChip Physical Well Layout (n = 60)",
    subtitle = "Three of five slides hold exclusively single-diagnosis samples; only slide 9980092021 provides balanced within-slide contrast",
    x = "BeadChip Column",
    y = "BeadChip Row"
  ) +
  theme_pub +
  theme(
    panel.grid = element_blank(),
    legend.position = "bottom",
    strip.text = element_text(size = 8, lineheight = 1.1)
  )

ggsave(file.path(fig_dir, "Figure1_GSE80468_BeadChip_layout.png"), p_fig1, width = 10.5, height = 4.6, dpi = 300)
ggsave(file.path(fig_dir, "Figure1_GSE80468_BeadChip_layout.pdf"), p_fig1, width = 10.5, height = 4.6)

# ==============================================================================
# FIGURE 2: GSE80468 EWAS Collapse (QQ Plots + Lambda + Bar Chart)
# ==============================================================================
cat("=== Generating Figure 2: GSE80468 EWAS QQ & Collapse ===\n")
b804 <- as.data.frame(fread(file.path(res_dir, "biomarkers_GSE80468.csv")))
b804 <- b804[b804$qc_pass == TRUE, ]
cell_cols <- c("Bas", "Bmem", "Bnv", "CD4mem", "CD4nv", "CD8mem", "CD8nv", "Eos", "Mono", "Neu", "NK", "Treg")
pca804 <- prcomp(b804[, cell_cols], center = TRUE, scale. = TRUE)
ve804 <- cumsum(pca804$sdev^2 / sum(pca804$sdev^2))
k804 <- which(ve804 >= 0.90)[1]
for (j in seq_len(k804)) b804[[paste0("cell_PC", j)]] <- pca804$x[, j]
b804$diagnosis  <- factor(b804$diagnosis, levels = c("Control", "PCOS"))
b804$sentrix_id <- factor(b804$sentrix_id)

obj804 <- readRDS("data/processed/GSE80468_noob.rds")
beta_ewas <- obj804$beta_ewas[, b804$gsm]
rm(obj804); gc()
b_clamp <- pmin(pmax(beta_ewas, 1e-4), 1 - 1e-4)
m_ewas <- log2(b_clamp / (1 - b_clamp))
rm(beta_ewas, b_clamp); gc()

calc_lambda <- function(pvals) {
  median(qchisq(1 - pvals, df = 1), na.rm = TRUE) / qchisq(0.5, df = 1)
}

get_qq_df <- function(design_formula, label) {
  des <- model.matrix(design_formula, data = b804)
  fit <- eBayes(lmFit(m_ewas, des))
  tt <- topTable(fit, coef = "diagnosisPCOS", number = Inf, sort.by = "P")
  pvals <- sort(tt$P.Value)
  n_p <- length(pvals)
  exp_p <- -log10(ppoints(n_p))
  obs_p <- -log10(pvals)
  lam <- calc_lambda(pvals)
  # Thin points with expected -log10(p) < 2.5 for crisp vector PDF, keep all tail points
  keep_idx <- unique(c(which(exp_p >= 2.5), seq(1, n_p, by = 200)))
  list(
    qq = data.frame(
      expected = exp_p[keep_idx],
      observed = obs_p[keep_idx],
      model = sprintf("%s (lambda = %.2f)", label, lam),
      model_short = label
    ),
    summary = data.frame(
      model_short = label,
      n_fdr05 = sum(tt$adj.P.Val < 0.05),
      lambda = lam
    )
  )
}

q1 <- get_qq_df(~ diagnosis, "Naive (no slide)")
q2 <- get_qq_df(as.formula(paste("~ diagnosis +", paste0("cell_PC", 1:k804, collapse = " + "))), "Naive + 7 cell PCs")
q3 <- get_qq_df(~ diagnosis + sentrix_id, "Slide adjusted")
q4 <- get_qq_df(as.formula(paste("~ diagnosis + sentrix_id +", paste(cell_cols[-1], collapse = " + "))), "Slide + 11 cells")
rm(m_ewas); gc()

qq_all <- bind_rows(q1$qq, q2$qq, q3$qq, q4$qq)
mod_levels <- c(q2$qq$model[1], q1$qq$model[1], q3$qq$model[1], q4$qq$model[1])
qq_all$model <- factor(qq_all$model, levels = mod_levels)

pal_qq <- setNames(c("#B2182B", "#EF8A62", "#2166AC", "#1B7837"), mod_levels)

p_qq <- ggplot(qq_all, aes(x = expected, y = observed, colour = model)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  geom_line(linewidth = 0.9, alpha = 0.9) +
  geom_point(data = qq_all %>% filter(expected > 4.5), size = 1.1, alpha = 0.85) +
  scale_colour_manual(values = pal_qq, name = "EWAS Specification") +
  labs(
    title = "A. EWAS Quantile-Quantile Plots (456,592 Probes)",
    x = expression(bold("Expected " * -log[10](p))),
    y = expression(bold("Observed " * -log[10](p)))
  ) +
  theme_pub +
  theme(legend.position = c(0.35, 0.80),
        legend.background = element_rect(fill = alpha("white", 0.9), colour = "grey70", linewidth = 0.3),
        legend.key.height = unit(0.42, "cm"))

bar_df <- bind_rows(q1$summary, q2$summary, q3$summary, q4$summary)
bar_df$model_short <- factor(bar_df$model_short,
                             levels = c("Naive (no slide)", "Naive + 7 cell PCs", "Slide adjusted", "Slide + 11 cells"))
bar_df$bar_col <- ifelse(bar_df$n_fdr05 > 0, "Confounded", "Slide-controlled")

p_bar <- ggplot(bar_df, aes(x = model_short, y = n_fdr05, fill = bar_col)) +
  geom_col(width = 0.62, colour = "black", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%s\n(lambda = %.2f)", comma(n_fdr05), lambda)),
            vjust = -0.3, size = 3.0, fontface = "bold", colour = "black", lineheight = 0.95) +
  scale_fill_manual(values = c("Confounded" = "#D95F02", "Slide-controlled" = "#2166AC"), guide = "none") +
  scale_y_continuous(limits = c(0, 7400), labels = comma) +
  labs(
    title = "B. Genome-Wide Significant DMPs (BH FDR < 0.05)",
    x = "EWAS Model Specification",
    y = "Number of Significant DMPs"
  ) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 18, hjust = 1))

p_fig2 <- (p_qq | p_bar) + plot_layout(widths = c(1.15, 1))
ggsave(file.path(fig_dir, "Figure2_GSE80468_EWAS_QQ_collapse.png"), p_fig2, width = 10.5, height = 4.8, dpi = 300)
ggsave(file.path(fig_dir, "Figure2_GSE80468_EWAS_QQ_collapse.pdf"), p_fig2, width = 10.5, height = 4.8)

# ==============================================================================
# FIGURE 3: GSE213363 59-SNP Correlation Heatmap + Slide 203219650139 Zoom
# ==============================================================================
cat("=== Generating Figure 3: GSE213363 59-SNP Heatmap & Slide Zoom ===\n")
meta213 <- fread(file.path(res_dir, "qc_GSE213363.csv"))
meta213$Basename <- file.path("data/GSE213363/idats", meta213$idat_basename)

n213 <- nrow(meta213)
chunk_size <- 28
snp_list <- vector("list", ceiling(n213 / chunk_size))
for (k in seq_len(ceiling(n213 / chunk_size))) {
  idx <- ((k - 1) * chunk_size + 1):min(k * chunk_size, n213)
  rg <- read.metharray.exp(targets = as.data.frame(meta213[idx, ]), extended = FALSE, force = TRUE)
  colnames(rg) <- meta213$gsm[idx]
  snp_list[[k]] <- getSnpBeta(rg)
  rm(rg); gc()
}
snp_mat <- do.call(cbind, snp_list)
cor_mat <- cor(snp_mat, use = "pairwise.complete.obs")

# Order samples by arm (Resistance first, Aerobic second), numeric subject ID, Pre then Post
meta213 <- meta213 %>%
  mutate(
    sub_num = as.integer(sub("^S", "", subject_id)),
    tp_ord = ifelse(timepoint == "Pre", 1, 2),
    arm_ord = ifelse(arm == "Resistance", 1, 2)
  ) %>%
  arrange(arm_ord, sub_num, tp_ord)

ord_gsm <- meta213$gsm
cor_ord <- cor_mat[ord_gsm, ord_gsm]
n_res <- sum(meta213$arm == "Resistance") # 60 arrays (30 subjects)

# Long format for full heatmap
hm_df <- expand.grid(i = seq_len(n213), j = seq_len(n213))
hm_df$r <- as.vector(cor_ord)

# Locate key subjects for callout annotations
sub_mid <- meta213 %>%
  mutate(idx = row_number()) %>%
  group_by(subject_id, arm) %>%
  summarise(mid = mean(idx), mn = min(idx), mx = max(idx), .groups = "drop")

get_mid <- function(s) sub_mid$mid[sub_mid$subject_id == s]

cross_ann <- data.frame(
  x = c(get_mid("S35"), get_mid("S33"), get_mid("S31")),
  y = c(get_mid("S18"), get_mid("S19"), get_mid("S28")),
  lab = c("S18 / S35", "S19 / S33", "S28 / S31")
)
mis_ann <- data.frame(
  x = c(get_mid("S10"), get_mid("S11"), get_mid("S22")),
  y = c(get_mid("S10"), get_mid("S11"), get_mid("S22")),
  lab = c("S10*", "S11*", "S22*")
)

p_hm_full <- ggplot(hm_df, aes(x = i, y = j, fill = r)) +
  geom_raster() +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0.5, limits = c(-0.2, 1.0), name = "59-SNP\nPearson r") +
  geom_vline(xintercept = n_res + 0.5, colour = "black", linewidth = 0.6, linetype = "dashed") +
  geom_hline(yintercept = n_res + 0.5, colour = "black", linewidth = 0.6, linetype = "dashed") +
  # Highlight the 3 cross-arm identical pairs in upper-left/lower-right off-diagonal
  geom_point(data = cross_ann, aes(x = x, y = y), inherit.aes = FALSE,
             shape = 21, size = 4.5, stroke = 1.1, colour = "black", fill = NA) +
  geom_text(data = cross_ann, aes(x = x + 3, y = y - 6, label = lab), inherit.aes = FALSE,
            size = 2.6, fontface = "bold", colour = "black", hjust = 0) +
  # Highlight the 3 mismatched pairs on diagonal
  geom_point(data = mis_ann, aes(x = x, y = y), inherit.aes = FALSE,
             shape = 0, size = 4.0, stroke = 1.0, colour = "#006837") +
  annotate("text", x = 30, y = 116, label = "Resistance (n = 60)", fontface = "bold", size = 3.0) +
  annotate("text", x = 86, y = 116, label = "Aerobic (n = 52)", fontface = "bold", size = 3.0) +
  annotate("text", x = 18, y = 92, label = "Green squares: mismatched\npairs (S10, S11, S22)\nBlack circles: cross-arm\nidentical pairs (r > 0.99)",
           size = 2.5, hjust = 0, colour = "black") +
  scale_x_continuous(breaks = c(1, 30, 60, 86, 112), expand = c(0.01, 0.01)) +
  scale_y_reverse(breaks = c(1, 30, 60, 86, 112), limits = c(113, -4), expand = c(0.01, 0.01)) +
  coord_fixed() +
  labs(
    title = "A. All-vs-All 59-SNP Matrix (112 Arrays)",
    x = "Array Index (Ordered by Arm & Subject)",
    y = "Array Index"
  ) +
  theme_pub +
  theme(panel.grid = element_blank(), legend.position = "right")

# Panel B: Zoom on slide 203219650139 (8 arrays: S9, S10, S11, S12)
s_meta <- meta213 %>%
  filter(as.character(sentrix_id) == "203219650139") %>%
  arrange(sentrix_pos) %>%
  mutate(lbl = paste0(subject_id, " ", timepoint, "\n(", sentrix_pos, ")"))

s_gsms <- s_meta$gsm
s_cor <- cor_mat[s_gsms, s_gsms]
s_df <- expand.grid(r_idx = seq_along(s_gsms), c_idx = seq_along(s_gsms))
s_df$r <- as.vector(s_cor)
s_df$row_lbl <- factor(s_meta$lbl[s_df$r_idx], levels = rev(s_meta$lbl))
s_df$col_lbl <- factor(s_meta$lbl[s_df$c_idx], levels = s_meta$lbl)
s_df$txt_col <- ifelse(s_df$r > 0.78 | s_df$r < 0.0, "white", "black")

# Identify duplicate well cells (S10 Post vs S11 Post) and mismatched pair cells
s10_pre  <- s_meta$lbl[s_meta$subject_id == "S10" & s_meta$timepoint == "Pre"]
s10_post <- s_meta$lbl[s_meta$subject_id == "S10" & s_meta$timepoint == "Post"]
s11_pre  <- s_meta$lbl[s_meta$subject_id == "S11" & s_meta$timepoint == "Pre"]
s11_post <- s_meta$lbl[s_meta$subject_id == "S11" & s_meta$timepoint == "Post"]

dup_boxes <- data.frame(
  col_lbl = factor(c(s10_post, s11_post), levels = s_meta$lbl),
  row_lbl = factor(c(s11_post, s10_post), levels = rev(s_meta$lbl))
)

p_hm_zoom <- ggplot(s_df, aes(x = col_lbl, y = row_lbl, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.7) +
  geom_text(aes(label = sprintf("%.2f", r), colour = txt_col), size = 2.8, fontface = "bold") +
  geom_tile(data = dup_boxes, aes(x = col_lbl, y = row_lbl), inherit.aes = FALSE,
            fill = NA, colour = "black", linewidth = 1.4) +
  scale_colour_identity() +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0.5, limits = c(-0.2, 1.0), guide = "none") +
  coord_fixed() +
  labs(
    title = "B. Zoom: Slide 203219650139 Duplicate-Well Error",
    subtitle = "Black boxes: S10 Post (R04C01) & S11 Post (R06C01) identical (r = 0.995)",
    x = NULL, y = NULL
  ) +
  theme_pub +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 38, hjust = 1, size = 7.5),
    axis.text.y = element_text(size = 7.5)
  )

p_fig3 <- (p_hm_full | p_hm_zoom) + plot_layout(widths = c(1.15, 1.0))
ggsave(file.path(fig_dir, "Figure3_GSE213363_SNP_heatmap.png"), p_fig3, width = 11.5, height = 5.4, dpi = 300)
ggsave(file.path(fig_dir, "Figure3_GSE213363_SNP_heatmap.pdf"), p_fig3, width = 11.5, height = 5.4)

# ==============================================================================
# FIGURE 4: DunedinPACE Null Across the Three Analysis Tiers (n=56, 51, 45)
# ==============================================================================
cat("=== Generating Figure 4: DunedinPACE Across Three Tiers ===\n")
lmm_all <- fread(file.path(res_dir, "models_GSE213363_LMM_all_cohorts.csv"))
dp_tiers <- lmm_all %>%
  filter(biomarker == "DunedinPACE", model %in% c("LMM_main_unadj", "LMM_main_cellPC_adj")) %>%
  mutate(
    tier_label = case_when(
      cohort == "GSE213363_aslabelled56" ~ "Cohort A: As-labelled\n(n = 56 pairs)",
      cohort == "GSE213363_primary51"    ~ "Cohort B: Primary QC + SNP\n(n = 51 pairs)",
      cohort == "GSE213363_strict45"     ~ "Cohort C: Strict independent\n(n = 45 pairs)"
    ),
    tier_label = factor(tier_label, levels = c(
      "Cohort C: Strict independent\n(n = 45 pairs)",
      "Cohort B: Primary QC + SNP\n(n = 51 pairs)",
      "Cohort A: As-labelled\n(n = 56 pairs)"
    )),
    spec = ifelse(model == "LMM_main_unadj", "Unadjusted (slide-controlled)", "12-cell-PC adjusted"),
    spec = factor(spec, levels = c("Unadjusted (slide-controlled)", "12-cell-PC adjusted")),
    ann_txt = sprintf("beta = %+.4f (95%% CI %+.4f, %+.4f) | p = %.3f, q = %.3f",
                      beta_raw, ci_low_raw, ci_high_raw, p_value, q_value)
  )

pd <- position_dodge(width = 0.45)

p_fig4 <- ggplot(dp_tiers, aes(x = beta_raw, y = tier_label, colour = spec, shape = spec)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30", linewidth = 0.7) +
  geom_errorbarh(aes(xmin = ci_low_raw, xmax = ci_high_raw), height = 0.16, linewidth = 0.85, position = pd) +
  geom_point(size = 3.2, position = pd) +
  geom_text(aes(x = 0.0155, label = ann_txt), position = pd, hjust = 0, size = 2.85, show.legend = FALSE) +
  scale_colour_manual(values = c("Unadjusted (slide-controlled)" = "#1F78B4", "12-cell-PC adjusted" = "#D95F02"),
                      name = "Model Specification") +
  scale_shape_manual(values = c("Unadjusted (slide-controlled)" = 17, "12-cell-PC adjusted" = 16),
                     name = "Model Specification") +
  scale_x_continuous(limits = c(-0.036, 0.088), breaks = c(-0.03, -0.02, -0.01, 0, 0.01)) +
  labs(
    title = "Consistency of the Null DunedinPACE Exercise Effect Across Analysis Tiers (GSE213363)",
    subtitle = "Post vs Pre 16-week supervised exercise effect (biological years per chronological year, 95% CI); all models null after BH FDR",
    x = "DunedinPACE Post vs Pre Change (95% CI)",
    y = NULL
  ) +
  theme_pub +
  theme(
    legend.position = "bottom",
    panel.grid.major.y = element_blank()
  )

ggsave(file.path(fig_dir, "Figure4_DunedinPACE_tiers_forest.png"), p_fig4, width = 9.8, height = 4.6, dpi = 300)
ggsave(file.path(fig_dir, "Figure4_DunedinPACE_tiers_forest.pdf"), p_fig4, width = 9.8, height = 4.6)

cat("=== ALL 4 NEW FIGURES GENERATED SUCCESSFULLY ===\n")
