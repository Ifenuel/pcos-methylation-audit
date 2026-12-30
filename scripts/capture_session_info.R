#!/usr/bin/env Rscript
# Run from the repository root: Rscript scripts/capture_session_info.R

pkgs <- c(
  "minfi",
  "IlluminaHumanMethylation450kmanifest",
  "IlluminaHumanMethylation450kanno.ilmn12.hg19",
  "IlluminaHumanMethylationEPICmanifest",
  "IlluminaHumanMethylationEPICanno.ilm10b4.hg19",
  "EpiDISH", "DunedinPACE", "limma", "lme4", "lmerTest",
  "data.table", "dplyr", "tidyr",
  "ggplot2", "ggrepel", "patchwork"
)

loaded <- suppressPackageStartupMessages(vapply(pkgs, function(p) {
  requireNamespace(p, quietly = TRUE)
}, logical(1)))
if (!all(loaded)) warning("Not installed: ", paste(pkgs[!loaded], collapse = ", "))
invisible(suppressPackageStartupMessages(lapply(c("minfi", "EpiDISH", "DunedinPACE", "limma",
  "lme4", "lmerTest", "data.table", "dplyr", "tidyr", "ggplot2", "ggrepel", "patchwork"),
  function(p) if (requireNamespace(p, quietly = TRUE)) library(p, character.only = TRUE))))

si <- sessionInfo()
writeLines(capture.output(print(si)), "sessioninfo.txt")

ip <- installed.packages()
ip <- ip[order(rownames(ip)), , drop = FALSE]
rows <- vapply(rownames(ip), function(p) {
  priority <- if (is.na(ip[p, "Priority"])) "-" else ip[p, "Priority"]
  paste(p, ip[p, "Version"], priority, if (p %in% pkgs) "yes" else "no", sep = "\t")
}, character(1))
writeLines(c(
  paste0("# ", R.version.string),
  paste0("# Bioconductor ", as.character(BiocManager::version())),
  "# All R packages installed in the analysis environment, including dependencies.",
  "package\tversion\tpriority\tdirect_dependency",
  rows
), "packages.txt")

d <- as.list(packageDescription("DunedinPACE"))
print(unlist(d[grep("Version|Remote|Github", names(d))]))
