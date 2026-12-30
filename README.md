# PCOS whole-blood DNA methylation: data-integrity audit and epigenetic biomarker reanalysis

**Emmanuel Ifeoluwa Awoyo** ([ORCID 0009-0008-5052-5389](https://orcid.org/0009-0008-5052-5389))  
Department of Physiology, Federal University of Technology, Akure, Nigeria

## Summary

This analysis audits two public whole-blood DNA methylation datasets in polycystic ovary syndrome (PCOS). In the exercise trial GSE213363, genotype probes showed that three of 56 labelled before-and-after pairs did not match (S10, S11 and S22; correlations of -0.1275, 0.4051 and 0.2995). The after-training samples labelled S10 and S11 were genetically identical to each other (r = 0.9949), and three further pairs of labelled participants shared genotypes across the resistance and aerobic arms (12 arrays, three genotypes). In the case-control dataset GSE80468, three of five BeadChip slides contained only PCOS cases or only controls, and the 3,550 differentially methylated positions found without slide adjustment (FDR < 0.05) fell to zero after adjusting for slide. After 16 weeks of exercise, DunedinPACE in the 51 pairs that passed quality and identity checks changed from 0.9402 to 0.9266 (change -0.0136, 95% CI -0.0319 to 0.0048, p = 0.143, q = 0.412), and none of the 19 primary biomarkers changed significantly after multiple-testing correction in the 56-, 51- or 45-pair analyses.

The cross-arm genotype matches could reflect monozygotic twins, participation in both arms, or sample duplication; the deposited metadata do not distinguish between these explanations. Both datasets come from whole blood, and neither records chronological age or BMI in GEO. The exercise trial had no non-exercising PCOS control group. Previous analyses of GSE213363 by Miranda Furtado et al. (2024) and Garma and Quintela-Fandino (2024, [doi:10.1186/s13073-024-01387-4](https://doi.org/10.1186/s13073-024-01387-4)) examined other epigenetic clocks in the same trial.

The accompanying manuscript is *Data-integrity audit and epigenetic biomarker reanalysis of public whole-blood DNA methylation datasets in polycystic ovary syndrome* by Emmanuel Ifeoluwa Awoyo. The manuscript is maintained separately and is not included in this repository.

## Reproducing the analysis

### Software

The environment used R 4.5.0 and Bioconductor 3.20. The download scripts require Python 3.8 or later and curl.

| Package | Version |
|---|---|
| minfi | 1.54.1 |
| IlluminaHumanMethylation450kmanifest | 0.4.0 |
| IlluminaHumanMethylation450kanno.ilmn12.hg19 | 0.6.1 |
| IlluminaHumanMethylationEPICmanifest | 0.3.0 |
| IlluminaHumanMethylationEPICanno.ilm10b4.hg19 | 0.6.0 |
| EpiDISH | 2.24.0 |
| DunedinPACE | 0.99.0 |
| limma | 3.62.2 |
| lme4 | 1.1-37 |
| lmerTest | 3.1-3 |
| data.table | 1.17.0 |
| dplyr | 1.1.4 |
| tidyr | 1.3.1 |
| scales | 1.3.0 |
| ggplot2 | 3.5.1 |
| ggrepel | 0.9.6 |
| patchwork | 1.3.0 |

[`sessioninfo.txt`](sessioninfo.txt) contains the full R session information with these packages loaded. [`packages.txt`](packages.txt) lists every R package installed in the original environment and its version.

Install the dependencies in R:

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install(version = "3.20")
BiocManager::install(c(
  "minfi",
  "IlluminaHumanMethylation450kmanifest",
  "IlluminaHumanMethylation450kanno.ilmn12.hg19",
  "IlluminaHumanMethylationEPICmanifest",
  "IlluminaHumanMethylationEPICanno.ilm10b4.hg19",
  "EpiDISH", "limma", "lme4", "lmerTest",
  "data.table", "dplyr", "tidyr",
  "ggplot2", "ggrepel", "patchwork", "scales"
))
# DunedinPACE is licensed under GPL-3 by its original authors.
remotes::install_github("danbelsky/DunedinPACE@0a6e4682391240423bb1bd3b5ed9e2671df4a361")
```

### Run order

Run these commands from the repository root:

```bash
python3 scripts/00_download_data.py
python3 scripts/00b_download_weights.py
PCOS_SKIP_GSE213363_NORMALIZATION=1 Rscript scripts/01_qc_and_normalize.R
Rscript scripts/01b_normalize_GSE213363.R
Rscript scripts/01c_snp_audit_GSE213363.R
Rscript scripts/02_compute_biomarkers.R
Rscript scripts/03_statistical_models.R
Rscript scripts/04_make_figures.R
Rscript scripts/05_make_audit_and_tier_figures.R
```

| Script | Purpose |
|---|---|
| `scripts/00_download_data.py` | Downloads both GEO series, builds `data/<accession>/metadata.csv` from the series matrix, verifies archive SHA-256 checksums, and extracts the IDAT files. Tries GEO FTP first and falls back to the same files on NCBI's HTTPS mirror. Use `--https` to start with HTTPS, or `--metadata-only` to fetch only sample metadata. |
| `scripts/00b_download_weights.py` | Downloads the published biomarker coefficients from pinned commits of [biolearn](https://github.com/bio-learn/biolearn) and [EpiScores for protein levels](https://github.com/DanniGadd/EpiScores-for-protein-levels), and verifies their checksums. These third-party files are excluded from version control and remain under their original licences. |
| `scripts/01_qc_and_normalize.R` | Runs sample quality control, sex prediction and SNP checks for both datasets; normalizes GSE80468 with Noob. GSE80468 probes are filtered by detection p-value, sex chromosome and common SNPs. |
| `scripts/01b_normalize_GSE213363.R` | Normalizes GSE213363 with single-sample Noob (`dyeMethod = "single"`) in four chunks of 28 arrays. This is the normalization used for the reported results. |
| `scripts/01c_snp_audit_GSE213363.R` | Compares all GSE213363 arrays using the 59 EPIC genotype probes. |
| `scripts/02_compute_biomarkers.R` | Calculates DunedinPACE, a methylation-based estimate of telomere length, other epigenetic clocks, cardiometabolic and inflammatory methylation scores, and 12-cell EpiDISH estimates. |
| `scripts/03_statistical_models.R` | Fits case-control models, the GSE80468 epigenome-wide association analysis, longitudinal exercise models, sensitivity analyses and cross-cohort comparisons. |
| `scripts/04_make_figures.R` | Draws the main biomarker figures and supplementary figure S1 from the CSV files in `results/`. It can be run on its own without downloading data. |
| `scripts/05_make_audit_and_tier_figures.R` | Draws the separate audit figures. Also requires the processed GSE80468 data and the GSE213363 IDAT files; saves session information to `results/sessionInfo.txt`. |
| `scripts/capture_session_info.R` | Regenerates `sessioninfo.txt` and `packages.txt`. |

The GEO archives occupy about 2.5 GB, and extracting them roughly doubles that amount. Allow at least 10 GB of free disk space. The original analysis was run on a machine with about 15 GB of memory.

Without the environment variable, `01_qc_and_normalize.R` also attempts a single-pass normalization of all 112 GSE213363 arrays, which can exhaust memory. With the variable set, it stops after saving the quality-control results for both datasets. Always run `01b`, even if `01` completes, to reproduce the reported normalization.

Rerunning the pipeline overwrites `results/` and `figures/`. Compared with the scripts used for the original run, the copies here resolve paths relative to the repository root, and script `01` has the optional early exit described above. The analytical calculations are unchanged.

### Analysis cohorts

- GSE213363, as labelled (n = 56): all pairs deposited in GEO; 30 resistance training and 26 aerobic training.
- GSE213363, primary (n = 51): excludes S1 and S12 because their baseline arrays failed quality control, and S10, S11 and S22 because the before and after genotypes did not match.
- GSE213363, strict (n = 45): further excludes S18/S35, S19/S33 and S28/S31, the three pairs of labelled participants with matching genotypes across arms.
- GSE80468 (n = 60): 30 participants with PCOS and 30 healthy controls, all passing quality control.

## Results

The `.csv` files in `results/` are comma-separated tables. FDR values (`q_value`, `adj.P.Val`, `arm_q`) are Benjamini-Hochberg adjusted p-values. The `Basename` column in the saved quality-control and biomarker tables retains the local file paths from the original run.

| File | Contents |
|---|---|
| `results/qc_GSE213363.csv` | Metadata, detection p-values, signal intensities, predicted sex and quality-control status for each of the 112 GSE213363 arrays. |
| `results/qc_GSE80468.csv` | The same quality-control measures for each of the 60 GSE80468 arrays, plus each array's highest genotype correlation with another array. |
| `results/snp_pair_check_GSE213363.csv` | Genotype correlation for each of the 56 labelled GSE213363 before-and-after pairs, the baseline array's best match, and whether the pair was verified. |
| `results/snp_all_high_cor_pairs_GSE213363.csv` | All unique pairs of GSE213363 arrays with genotype correlation greater than 0.80, including matches between differently labelled participants. |
| `results/snp_flagged_samples_detail_GSE213363.csv` | The three closest genotype matches for the 14 arrays from S10, S11, S22, S18, S28, S31 and S35. Matches for the remaining cross-arm participants, S19 and S33, are in the high-correlation table. |
| `results/biomarker_cpg_coverage.csv` | For each cohort and biomarker, the source of the coefficients and the number and percentage of required CpGs present. |
| `results/biomarkers_GSE213363.csv` | Per-array methylation scores, epigenetic clocks, estimated immune-cell fractions and derived immune ratios for GSE213363. |
| `results/biomarkers_GSE80468.csv` | Per-array methylation scores, epigenetic clocks, estimated immune-cell fractions and derived immune ratios for GSE80468. |
| `results/models_GSE80468.csv` | PCOS versus control comparisons for each biomarker in GSE80468, under models with and without adjustment for slide, immune cells or the methylation score for BMI. |
| `results/ewas_audit_GSE80468.csv` | Counts of differentially methylated positions across 456,592 autosomal probes under five limma models, with minimum p-values, minimum FDR values and genomic inflation factors. |
| `results/ewas_top50_unadj_GSE80468.csv` | The 50 GSE80468 probes with the smallest p-values in the slide-adjusted model without immune-cell adjustment. |
| `results/ewas_top50_celladj_GSE80468.csv` | The 50 GSE80468 probes with the smallest p-values in the model adjusted for slide and immune-cell principal components. |
| `results/models_GSE213363_LMM_primary51.csv` | Linear mixed-model results for the primary 51 pairs: overall time effects, time-by-arm interactions and arm-specific changes, with and without immune-cell adjustment. |
| `results/models_GSE213363_LMM_all_cohorts.csv` | The same mixed models repeated for the 56-, 51- and 45-pair cohorts. |
| `results/models_GSE213363_ANCOVA_primary51.csv` | Comparison of resistance and aerobic training in the primary 51 pairs, modelling each post-training score against baseline score and training arm. |
| `results/models_GSE213363_ANCOVA_all_cohorts.csv` | The same baseline-adjusted comparison between training arms in all three cohorts. |
| `results/models_GSE213363_LOSO_primary51.csv` | Leave-one-slide-out analysis in the primary 51 pairs: range of time-effect estimates and p-values, and whether the direction of the estimate was unchanged. |
| `results/sensitivity_cohorts_56_51_45_GSE213363.csv` | Standardized time effects, p-values and FDR values for the 19 primary biomarkers side by side across the three cohorts. |
| `results/cross_cohort_concordance_table.csv` | Biomarker-level comparison of the PCOS-versus-control effect in GSE80468 with the post-versus-pre exercise effect in GSE213363, indicating opposite directions. |
| `results/cross_cohort_concordance_summary.csv` | Counts of reversed effects, binomial tests, and Pearson and Spearman correlations between the two cohorts for each cross-cohort comparison. |
| `results/sessionInfo.txt` | R session information recorded when the separate audit figures were generated by script 05. |

## Figures

Each figure is provided as a 300 dpi PNG and a vector PDF.

| File | Contents |
|---|---|
| `figures/Figure1_combined_4panel.png`, `figures/Figure1_combined_4panel.pdf` | Combined four-panel figure containing panels A to D below. |
| `figures/Figure1A_immune_remodeling.png`, `figures/Figure1A_immune_remodeling.pdf` | Methylation-inferred neutrophil-to-lymphocyte ratio and regulatory T-cell fraction in paired GSE213363 samples and in GSE80468 cases and controls. |
| `figures/Figure1B_DunedinPACE.png`, `figures/Figure1B_DunedinPACE.pdf` | Paired DunedinPACE values before and after exercise in GSE213363, with GSE80468 values shown for reference. |
| `figures/Figure1C_EpiScores_forest.png`, `figures/Figure1C_EpiScores_forest.pdf` | Forest plot of standardized exercise effects on the 19 primary biomarkers in the 51-pair cohort, before and after adjustment for immune cells. |
| `figures/Figure1D_cross_cohort_reversal.png`, `figures/Figure1D_cross_cohort_reversal.pdf` | Scatter plot comparing PCOS-associated effects in GSE80468 with exercise-associated changes in GSE213363. |
| `figures/FigureS1_audit_SNP_and_EWAS.png`, `figures/FigureS1_audit_SNP_and_EWAS.pdf` | Supplementary data-integrity figure: genotype correlations of the labelled GSE213363 pairs, and the number of differentially methylated positions in GSE80468 with and without slide adjustment. |
| `figures/Figure1_GSE80468_BeadChip_layout.png`, `figures/Figure1_GSE80468_BeadChip_layout.pdf` | Position of each GSE80468 sample on its BeadChip slide, coloured by PCOS or control status. |
| `figures/Figure2_GSE80468_EWAS_QQ_collapse.png`, `figures/Figure2_GSE80468_EWAS_QQ_collapse.pdf` | Quantile-quantile plots and counts of differentially methylated positions in GSE80468 under four models, showing the fall from 3,550 positions to zero after slide adjustment. |
| `figures/Figure3_GSE213363_SNP_heatmap.png`, `figures/Figure3_GSE213363_SNP_heatmap.pdf` | Pairwise correlations across 59 genotype probes for all 112 GSE213363 arrays, with a detailed view of slide 203219650139. |
| `figures/Figure4_DunedinPACE_tiers_forest.png`, `figures/Figure4_DunedinPACE_tiers_forest.pdf` | DunedinPACE changes after exercise in the 56-, 51- and 45-pair GSE213363 cohorts, before and after adjustment for immune cells. |

![Combined figure](figures/Figure1_combined_4panel.png)

## Data availability

Both datasets are publicly available from the NCBI Gene Expression Omnibus:

- [GSE213363](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213363): Illumina MethylationEPIC, whole blood from women with PCOS before and after 16 weeks of exercise.
- [GSE80468](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE80468): Illumina HumanMethylation450, whole blood from Chinese women with PCOS and healthy controls.

The raw data and processed methylation matrices are not redistributed in this repository. Use `scripts/00_download_data.py` to obtain them directly from GEO.

## Citation

If you use this analysis, please cite:

> Awoyo EI. Data-integrity audit and epigenetic biomarker reanalysis of public whole-blood DNA methylation datasets in polycystic ovary syndrome. Unpublished manuscript. 2026.

```bibtex
@unpublished{awoyo2026pcos,
  author = {Awoyo, Emmanuel Ifeoluwa},
  title  = {Data-integrity audit and epigenetic biomarker reanalysis of public whole-blood {DNA} methylation datasets in polycystic ovary syndrome},
  year   = {2026},
  note   = {Unpublished manuscript. ORCID: 0009-0008-5052-5389}
}
```

Please also cite the original studies that generated the data.

## Acknowledgements

I thank the researchers who generated and deposited both datasets, and the women who participated in those studies.

- **GSE213363:** Miranda Furtado CL, Hansen M, Kogure GS, Ribeiro VB, Taylor N, Racy Soares M, et al. Resistance and aerobic training increases genome-wide DNA methylation in women with polycystic ovary syndrome. *Epigenetics*. 2024;19(1):2305082. [doi:10.1080/15592294.2024.2305082](https://doi.org/10.1080/15592294.2024.2305082). [PMID 38245873](https://pubmed.ncbi.nlm.nih.gov/38245873/).
- **GSE80468:** Li S, Zhu D, Duan H, Ren A, Glintborg D, Andersen M, et al. Differential DNA methylation patterns of polycystic ovarian syndrome in whole blood of Chinese women. *Oncotarget*. 2017;8(13):20656-20666. [doi:10.18632/oncotarget.9327](https://doi.org/10.18632/oncotarget.9327). [PMID 27192117](https://pubmed.ncbi.nlm.nih.gov/27192117/).

The methylation scores were developed by other researchers. DunedinPACE was calculated with the package by Belsky and colleagues; other coefficients were taken from biolearn and from the weight files published for the Gadd et al. protein methylation scores.

## Licence

The code written for this project is released under the [MIT License](LICENSE). Copyright (c) 2026 Emmanuel Ifeoluwa Awoyo.
