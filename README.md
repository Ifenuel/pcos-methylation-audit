# Slide confounding undermines published PCOS DNA methylation biomarkers: A multi-cohort audit

**Emmanuel Ifeoluwa Awoyo** ([ORCID 0009-0008-5052-5389](https://orcid.org/0009-0008-5052-5389))  
Department of Physiology, Federal University of Technology, Akure, Nigeria

## Summary

This repository contains the reproducible R and Python code and derived summary tables for a multi-cohort technical audit of public human polycystic ovary syndrome (PCOS) DNA methylation studies across GEO and ArrayExpress. Across the 8 public human PCOS DNA methylation datasets (4 Illumina BeadChip array cohorts totaling 228 arrays across whole blood, granulosa lutein cells, and subcutaneous adipose tissue), both case-control cohorts with raw IDAT files exhibit severe BeadChip slide-by-diagnosis confounding:

- **GSE80468 (whole blood, Illumina 450K, n = 60):** 3 of 5 slides hold a single diagnosis (Fisher p = 9.88e-12, Cramér's V = 0.863); 3,550 naive differentially methylated positions (DMPs, FDR < 0.05; lambda = 1.700) fall to 0 after slide adjustment (lambda = 1.119; plus 11 leukocyte fractions lambda = 1.014). Re-evaluating the published 3-CpG blood classifier (Zeng et al., 2022) shows apparent AUC dropping from 0.838 (0.859 reproduced) to 0.574 under slide-residualized leave-one-out cross-validation within mixed-diagnosis slides (n = 24; LRT p = 0.132), with two probes carrying annotated SNPs (rs28746809, rs188025743). Zero of 7 published PANoptosis CpGs (Han et al., 2026) survive slide and leukocyte adjustment (p = 0.126 to 0.988).
- **E-MTAB-6672 (granulosa lutein cells, Illumina EPIC, n = 32):** All 4 slides hold a single diagnosis (Fisher p = 9.98e-9, Cramér's V = 1.000; 6,067 naive M-value DMPs, lambda = 1.480; slide fixed-effect model inestimable, 0 df). Pure slide-versus-slide inflation within Controls alone (lambda = 1.674) exceeds naive case-control inflation.
- **E-MTAB-3777 (subcutaneous adipose tissue, Illumina 450K, n = 24):** Processed GenomeStudio matrices only (Sentrix IDs unrecoverable); two export files are balanced by diagnosis (Cramér's V = 0.084) and yield 0 DMPs across all models (lambda = 0.679 to 0.722). Cross-cohort t-statistic correlations across 337,202 shared probes are near zero (|r| <= 0.067).
- **GSE213363 (whole blood longitudinal exercise trial, Illumina EPIC, n = 112 / 56 pairs):** Pre/post pairs are balanced on slide (V = 0.000), but exercise arm is slide-confounded (13 of 14 slides single-arm, V = 0.963; 358,079 naive baseline arm DMPs fall to 12 after slide adjustment). Built-in 59-SNP genotype checks flag 2 QC-failed baseline arrays (S1, S12), 3 mismatched pre/post pairs (S10, S11, S22), 1 duplicate-well error on slide 203219650139 (GSM6581055/GSM6581057, r = 0.9949), and 3 cross-arm identical genotype pairs (S18/S35, S19/S33, S28/S31; r = 0.9934 to 0.9974). DunedinPACE shows no significant change across sensitivity cohorts (primary verified n = 51: -0.0136, 95% CI -0.0319 to 0.0048, p = 0.143, q = 0.412).

The accompanying manuscript is *Slide confounding undermines published PCOS DNA methylation biomarkers: A multi-cohort audit* by Emmanuel Ifeoluwa Awoyo. The manuscript is maintained separately and is not included in this repository.

## Multi-cohort field audit (`field_audit/`)

The `field_audit/` directory extends the original whole-blood audit (`scripts/`, `results/`) across all public human PCOS Illumina array cohorts:

### Field-audit scripts (`field_audit/scripts/`)

| Script | Purpose |
|---|---|
| `field_audit/scripts/01_audit_EMTAB6672.R` | Parses Sentrix slide barcodes from E-MTAB-6672 raw EPIC IDATs, runs sex/SNP QC, quantifies slide-by-diagnosis confounding, and fits naive and within-group pure slide-vs-slide `limma` EWAS models. |
| `field_audit/scripts/02_audit_EMTAB3777.R` | Processes E-MTAB-3777 GenomeStudio adipose matrices, verifies sex and 65 `rs` probe relatedness, checks export-file balance, and fits naive, file-batch, and age/BMI-adjusted `limma` EWAS models. |
| `field_audit/scripts/03_field_audit_and_signature_replication.R` | Compiles the four-cohort confounding summary, evaluates cross-cohort t-statistic concordance across 337,202 shared probes, audits the Zeng et al. (2022) 3-CpG blood classifier, and tests replication of published candidate CpGs (Zeng et al., 2022; Han et al., 2026; Makrinou et al., 2020; Li et al., 2017). |
| `field_audit/scripts/04_annotate_and_make_figures.R` | Annotates published CpGs against `IlluminaHumanMethylation450kanno.ilmn12.hg19` (`SNPs.137CommonSingle`) and updates summary outputs. |
| `field_audit/scripts/05_manuscript_figures.R` | Generates the six final publication figures (`Fig1_slide_layouts` through `Fig6_dunedinpace_forest`) as 300 dpi PNG and vector PDF files. |

### Field-audit results (`field_audit/results/` and `field_audit/dataset_inventory.csv`)

| File | Contents |
|---|---|
| `field_audit/dataset_inventory.csv` | Inventory of all 8 public human PCOS DNA methylation datasets in GEO and ArrayExpress. |
| `field_audit/results/field_confounding_summary.csv` | Four-cohort summary of slide confounding, Fisher p-values, Cramér's V, genotype QC, and EWAS DMP counts/inflation. |
| `field_audit/results/qc_EMTAB6672.csv` | Sample-level QC, sex prediction, Sentrix slide/position, and max SNP correlation for all 32 E-MTAB-6672 arrays. |
| `field_audit/results/qc_EMTAB3777.csv` | Sample-level sex check, 65-rs relatedness, and GenomeStudio file batch for all 24 E-MTAB-3777 samples. |
| `field_audit/results/ewas_audit_EMTAB6672.csv` | Naive case-control and within-group pure slide-vs-slide EWAS summaries for E-MTAB-6672. |
| `field_audit/results/ewas_audit_EMTAB3777.csv` | Naive, file-batch, and age/BMI-adjusted EWAS summaries for E-MTAB-3777. |
| `field_audit/results/cross_cohort_ewas_concordance.csv` | Pairwise Pearson and Spearman correlations of moderated t-statistics across 337,202 shared probes. |
| `field_audit/results/xie2022_classifier_audit.csv` | Diagnostic AUC evaluation of the Zeng et al. (2022) 3-CpG blood classifier across confounded, mixed-slide, and cross-tissue regimes. |
| `field_audit/results/signature_replication_full.csv` | Probe-level replication of published candidate CpGs across naive, slide-adjusted, slide + cell-adjusted, and cross-cohort models. |
| `field_audit/results/published_cpgs_450k_annotation.csv` | Illumina 450K hg19 probe-SNP, SBE-SNP, and CpG-SNP annotations (`SNPs.137CommonSingle`) for published biomarker probes. |

### Final manuscript figures

Generated by `field_audit/scripts/05_manuscript_figures.R` (300 dpi PNG and vector PDF):

1. `Fig1_slide_layouts.{png,pdf}`: BeadChip slide-by-diagnosis well layouts for GSE80468 and E-MTAB-6672.
2. `Fig2_ewas_confounding_collapse.{png,pdf}`: Naive vs. slide/batch-adjusted DMP counts and genomic inflation (lambda) across the four Illumina cohorts.
3. `Fig3_zeng2022_auc_collapse.{png,pdf}`: Diagnostic AUC collapse of the Zeng et al. (2022) 3-CpG blood classifier in GSE80468.
4. `Fig4_published_cpg_replication.{png,pdf}`: Attenuation of published GSE80468 biomarker CpGs (Zeng et al., 2022; Han et al., 2026) after slide and leukocyte adjustment, with probe-SNP flags.
5. `Fig5_gse213363_snp_identity.{png,pdf}`: GSE213363 59-SNP genotype identity audit and slide 203219650139 duplicate-well zoom.
6. `Fig6_dunedinpace_forest.{png,pdf}`: Sensitivity forest plot of post- vs. pre-exercise DunedinPACE changes across GSE213363 cohorts (n = 56, 51, 45).

## Reproducing the whole-blood analysis (`scripts/`, `results/`)

### Software

The environment used R 4.5.0 with Bioconductor packages installed from the 3.21 repository (`BiocManager::version()` reported 3.20; authoritative package record in [`sessioninfo.txt`](sessioninfo.txt) and [`packages.txt`](packages.txt)).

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

### Run order (whole-blood pipeline)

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

## Data availability

All primary datasets are publicly available from NCBI GEO and EMBL-EBI ArrayExpress:

- [GSE80468](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE80468) (Li et al., 2017, *Oncotarget*)
- [E-MTAB-6672](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-6672) (Makrinou et al., 2020, *Molecular and Cellular Endocrinology*)
- [E-MTAB-3777](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-3777) (Kokosar et al., 2016, *Scientific Reports*)
- [GSE213363](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213363) (Miranda Furtado et al., 2024, *Epigenetics*)

Raw IDAT files and large `.rds` objects are not redistributed in this repository.

## Citation

If you use this code or audit, please cite:

> Awoyo EI. Slide confounding undermines published PCOS DNA methylation biomarkers: A multi-cohort audit. 2026.

```bibtex
@unpublished{awoyo2026pcos,
  author = {Awoyo, Emmanuel Ifeoluwa},
  title  = {Slide confounding undermines published {PCOS} {DNA} methylation biomarkers: A multi-cohort audit},
  year   = {2026},
  note   = {ORCID: 0009-0008-5052-5389}
}
```

## Licence

The code written for this project is released under the [MIT License](LICENSE). Copyright (c) 2026 Emmanuel Ifeoluwa Awoyo.
