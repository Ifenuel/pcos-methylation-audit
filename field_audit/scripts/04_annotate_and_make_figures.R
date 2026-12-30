#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})

base_dir <- "field_audit"
res_dir <- file.path(base_dir, "results")
fig_dir <- file.path(base_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# 1. Fix classification wording for GSE213363 in field_confounding_summary.csv
fs <- fread(file.path(res_dir, "field_confounding_summary.csv"))
fs[dataset == "GSE213363", classification := "Pre/post balanced on slide (81 paired DMPs), but arm 96% slide-confounded (358,079 -> 12 baseline DMPs) and severe 59-SNP sample-swap errors"]
fwrite(fs, file.path(res_dir, "field_confounding_summary.csv"))

# 2. Check 450K annotation & SNP status of Xie 2022 and Han 2026 CpGs
ann <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
rep_dt <- fread(file.path(res_dir, "signature_replication_full.csv"))
cgs <- rep_dt$cpg
ann_sub <- as.data.table(as.data.frame(ann[intersect(cgs, rownames(ann)), c("chr", "pos", "UCSC_RefGene_Name", "Relation_to_Island", "Probe_rs", "Probe_maf", "CpG_rs", "CpG_maf", "SBE_rs", "SBE_maf")]), keep.rownames = "cpg")
cat("=== PUBLISHED CPG 450K ANNOTATION & SNP CHECK ===\n")
print(ann_sub[cpg %in% c("cg23464743", "cg06834912", "cg00103771", "cg16555388", "cg04613133", "cg14348828")])
fwrite(ann_sub, file.path(res_dir, "published_cpgs_450k_annotation.csv"))

# Update gene names for Xie CpGs if present in UCSC_RefGene_Name
xie_genes <- setNames(ann_sub$UCSC_RefGene_Name, ann_sub$cpg)
for (cg in c("cg23464743", "cg06834912", "cg00103771")) {
  g <- strsplit(as.character(xie_genes[cg]), ";")[[1]][1]
  if (!is.na(g) && nzchar(g)) rep_dt[cpg == cg, gene := g]
}
fwrite(rep_dt, file.path(res_dir, "signature_replication_full.csv"))

# ==============================================================================
# FIGURE 1: Field-Wide Confounding Summary (2 panels)
# ==============================================================================
theme_pub <- theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 11.5, hjust = 0),
    plot.subtitle = element_text(size = 9.5, color = "grey30", hjust = 0),
    axis.title = element_text(face = "bold", size = 10.5),
    axis.text = element_text(color = "black", size = 9.5),
    legend.position = "bottom",
    legend.title = element_blank(),
    panel.grid.major.x = element_line(color = "grey92", linewidth = 0.4)
  )

df_v <- data.table(
  label = factor(c(
    "E-MTAB-6672\n(Granulosa, EPIC, n=32)\nSlide x Diagnosis",
    "GSE213363\n(Blood, EPIC, n=112)\nSlide x Exercise Arm",
    "GSE80468\n(Blood, 450K, n=60)\nSlide x Diagnosis",
    "E-MTAB-3777\n(Adipose, 450K, n=24)\nFile-batch x Diagnosis",
    "GSE213363\n(Blood, EPIC, n=112)\nSlide x Pre/Post Timepoint"
  ), levels = rev(c(
    "E-MTAB-6672\n(Granulosa, EPIC, n=32)\nSlide x Diagnosis",
    "GSE213363\n(Blood, EPIC, n=112)\nSlide x Exercise Arm",
    "GSE80468\n(Blood, 450K, n=60)\nSlide x Diagnosis",
    "E-MTAB-3777\n(Adipose, 450K, n=24)\nFile-batch x Diagnosis",
    "GSE213363\n(Blood, EPIC, n=112)\nSlide x Pre/Post Timepoint"
  ))),
  cramers_v = c(1.000, 0.963, 0.863, 0.084, 0.000),
  status = c("Severe confounding", "Severe confounding", "Severe confounding", "Balanced", "Balanced"),
  v_txt = c("V = 1.000 (4/4 single-group)", "V = 0.963 (13/14 single-arm)", "V = 0.863 (3/5 single-group)", "V = 0.084 (0/2 single-group)", "V = 0.000 (56/56 pairs same slide)")
)

p1a <- ggplot(df_v, aes(x = cramers_v, y = label, fill = status)) +
  geom_col(width = 0.62, color = "black", linewidth = 0.3) +
  geom_text(aes(label = v_txt), hjust = -0.05, size = 3.0, fontface = "bold") +
  scale_fill_manual(values = c("Severe confounding" = "#B22222", "Balanced" = "#2B6CB0")) +
  scale_x_continuous(limits = c(0, 1.52), breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
  labs(
    title = "A. Batch-by-Group Confounding Severity",
    subtitle = "Cramer's V across all four public human PCOS Illumina array cohorts",
    x = "Cramer's V (0 = balanced, 1 = complete confounding)",
    y = NULL
  ) +
  theme_pub

df_lam <- data.table(
  comparison = factor(c(
    "GSE80468\n(PCOS vs Ctrl)", "GSE80468\n(PCOS vs Ctrl)",
    "E-MTAB-6672\n(PCOS vs Ctrl)", "E-MTAB-6672\n(Pure Ctrl Slide)",
    "E-MTAB-3777\n(PCOS vs Ctrl)", "E-MTAB-3777\n(PCOS vs Ctrl)",
    "GSE213363\n(Baseline Arm)", "GSE213363\n(Baseline Arm)"
  ), levels = c(
    "GSE80468\n(PCOS vs Ctrl)",
    "E-MTAB-6672\n(PCOS vs Ctrl)",
    "E-MTAB-6672\n(Pure Ctrl Slide)",
    "E-MTAB-3777\n(PCOS vs Ctrl)",
    "GSE213363\n(Baseline Arm)"
  )),
  model = factor(c(
    "Naive", "Slide/Batch-adjusted",
    "Naive", "Pure technical slide",
    "Naive", "Slide/Batch-adjusted",
    "Naive", "Slide/Batch-adjusted"
  ), levels = c("Naive", "Slide/Batch-adjusted", "Pure technical slide")),
  lambda = c(1.700, 1.119, 1.480, 1.674, 0.699, 0.722, 7.810, 1.266),
  dmps_lbl = c("3,550", "0", "6,067*", "0 (pure batch)", "0", "0", "358,079", "12")
)

p1b <- ggplot(df_lam, aes(x = comparison, y = pmin(lambda, 3.0), fill = model)) +
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65, color = "black", linewidth = 0.3) +
  geom_text(aes(label = paste0("l=", sprintf("%.2f", lambda), "\n(", dmps_lbl, ")")),
            position = position_dodge(width = 0.72), vjust = -0.25, size = 2.65, lineheight = 0.9) +
  scale_fill_manual(values = c("Naive" = "#D95F02", "Slide/Batch-adjusted" = "#1B9E77", "Pure technical slide" = "#7570B3")) +
  scale_y_continuous(limits = c(0, 3.65), breaks = c(0, 1, 2, 3), labels = c("0", "1.0", "2.0", "3.0 (capped)")) +
  labs(
    title = "B. Genomic Inflation (lambda) & FDR < 0.05 DMPs",
    subtitle = "*E-MTAB-6672 fixed-effect slide adjustment is inestimable (V=1.0);\nGSE213363 naive arm bar capped at 3.0 (true lambda = 7.81)",
    x = NULL,
    y = "Genomic inflation factor (lambda)"
  ) +
  theme_pub +
  theme(axis.text.x = element_text(size = 8.5))

fig1 <- p1a + p1b + plot_layout(widths = c(1.05, 1.15))
ggsave(file.path(fig_dir, "Figure1_field_confounding_summary.png"), fig1, width = 13.5, height = 5.6, dpi = 300)
ggsave(file.path(fig_dir, "Figure1_field_confounding_summary.pdf"), fig1, width = 13.5, height = 5.6)

# ==============================================================================
# FIGURE 2: Published Signature Replication Heatmap + Xie 2022 AUC Collapse
# ==============================================================================
hm_dt <- rbindlist(list(
  rep_dt[, .(cpg, gene, source, cohort = "GSE80468\nNaive", db = gse80468_db_naive, p = gse80468_p_naive)],
  rep_dt[, .(cpg, gene, source, cohort = "GSE80468\nSlide-adj", db = gse80468_db_slide, p = gse80468_p_slide)],
  rep_dt[, .(cpg, gene, source, cohort = "GSE80468\nSlide+Cell", db = gse80468_db_slide, p = gse80468_p_slide_cell)],
  rep_dt[, .(cpg, gene, source, cohort = "E-MTAB-6672\nNaive (V=1.0)", db = emtab6672_db_naive, p = emtab6672_p_naive)],
  rep_dt[, .(cpg, gene, source, cohort = "E-MTAB-3777\nCov-adj", db = emtab3777_db_cov, p = emtab3777_p_cov)]
))
hm_dt[, probe_lbl := paste0(cpg, " (", gene, ")")]
probe_order <- rev(paste0(rep_dt$cpg, " (", rep_dt$gene, ")"))
hm_dt[, probe_lbl := factor(probe_lbl, levels = probe_order)]
hm_dt[, cohort := factor(cohort, levels = c("GSE80468\nNaive", "GSE80468\nSlide-adj", "GSE80468\nSlide+Cell", "E-MTAB-6672\nNaive (V=1.0)", "E-MTAB-3777\nCov-adj"))]
hm_dt[, signed_logp := ifelse(is.na(p), NA_real_, sign(db) * pmin(-log10(p), 6))]
hm_dt[, sig_star := ifelse(is.na(p), "NA", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", ""))))]

p2a <- ggplot(hm_dt, aes(x = cohort, y = probe_lbl, fill = signed_logp)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sig_star), size = 3.2, fontface = "bold") +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0,
                       limits = c(-6, 6), na.value = "grey88",
                       name = "Signed -log10(p)\n(capped +/-6)") +
  labs(
    title = "A. Published PCOS CpG Signatures Across Cohorts",
    subtitle = "* p<0.05, ** p<0.01, *** p<0.001; red = hypermethylated, blue = hypomethylated in PCOS",
    x = NULL, y = NULL
  ) +
  theme_pub +
  theme(panel.grid.major.x = element_blank(),
        axis.text.y = element_text(size = 8.3),
        axis.text.x = element_text(size = 8.5),
        legend.position = "right")

xie_dt <- fread(file.path(res_dir, "xie2022_classifier_audit.csv"))
xie_dt[, short_lbl := factor(c(
  "Published\n(Xie 2022, n=60)",
  "Reproduced Naive\nApparent (n=60)",
  "Naive 5-fold CV\n(n=60)",
  "Mixed Slides Only\nApparent (n=24)",
  "Mixed Slides Only\nLOOCV (n=24)",
  "External Transfer\nE-MTAB-6672 (n=32)",
  "External Transfer\nE-MTAB-3777 (n=24)"
), levels = rev(c(
  "Published\n(Xie 2022, n=60)",
  "Reproduced Naive\nApparent (n=60)",
  "Naive 5-fold CV\n(n=60)",
  "Mixed Slides Only\nApparent (n=24)",
  "Mixed Slides Only\nLOOCV (n=24)",
  "External Transfer\nE-MTAB-6672 (n=32)",
  "External Transfer\nE-MTAB-3777 (n=24)"
)))]
xie_dt[, grp := c("Confounded naive", "Confounded naive", "Confounded naive",
                  "Unconfounded / External", "Unconfounded / External",
                  "Unconfounded / External", "Unconfounded / External")]

p2b <- ggplot(xie_dt, aes(x = auc, y = short_lbl, fill = grp)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "grey35", linewidth = 0.6) +
  geom_col(width = 0.62, color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.3f", auc)), hjust = -0.15, size = 3.2, fontface = "bold") +
  scale_fill_manual(values = c("Confounded naive" = "#D95F02", "Unconfounded / External" = "#2B6CB0")) +
  scale_x_continuous(limits = c(0, 1.02), breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
  labs(
    title = "B. Xie et al. (2022) 3-CpG Classifier Collapse",
    subtitle = "ROC AUC before vs after removing BeadChip slide confounding\n(Likelihood ratio test over slide within mixed slides: p = 0.132)",
    x = "ROC AUC (dashed line = 0.50 chance)",
    y = NULL
  ) +
  theme_pub

fig2 <- p2a + p2b + plot_layout(widths = c(1.25, 1.0))
ggsave(file.path(fig_dir, "Figure2_signature_replication_and_xie_collapse.png"), fig2, width = 14.0, height = 6.8, dpi = 300)
ggsave(file.path(fig_dir, "Figure2_signature_replication_and_xie_collapse.pdf"), fig2, width = 14.0, height = 6.8)
cat("=== Figures saved successfully ===\n")
