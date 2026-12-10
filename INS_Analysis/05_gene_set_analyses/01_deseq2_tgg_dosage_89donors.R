#!/usr/bin/env Rscript
# Description
#   DESeq2 on donor pseudobulk counts, 89 donors without an AGT haplotype:
#     ~ sex + age + bmi + diabetes + log_beta + TGG
#     ~ sex + age + bmi + diabetes + ancestry + log_beta + TGG
#   TGG = rs3842753-G copies (AAT reference); log_beta = log number of β cells; continuous covariates
#   z-scored; genes with >= 10 counts in >= 3 donors; Wald test for TGG, unshrunken.
#
# Inputs
#   ../Iset_analysis_4.01_haplotype_dosage_module_donors_20261127/results/donor_pseudobulk_counts_20261127.tsv.gz
#   ../Iset_analysis_4.01_haplotype_dosage_module_donors_20261127/results/donor_sample_sheet_20261127.tsv
#
# Outputs
#   results/DESeq2_TGG_dosage_results_89donors{,_ancestry}_20261206.tsv
#   results/DESeq2_dds_89donors{,_ancestry}_20261206.rds
suppressPackageStartupMessages({library(data.table); library(DESeq2)})
set.seed(20261124)
S <- "../Iset_analysis_4.01_haplotype_dosage_module_donors_20261127/results"

dc <- fread(file.path(S, "donor_pseudobulk_counts_20261127.tsv.gz")); dm <- as.matrix(dc[, -1]); rownames(dm) <- dc$gene
sheet <- fread(file.path(S, "donor_sample_sheet_20261127.tsv"))
keep_d <- sheet[n_treated == 0 & TGG + AAT == 2, donor]
sheet <- sheet[match(keep_d, donor)]
cnt <- dm[, sheet$donor]
cd <- data.frame(
  row.names = sheet$donor,
  sex       = factor(sheet$sex, levels = c("female", "male")),
  age       = as.numeric(scale(sheet$age)),
  bmi       = as.numeric(scale(sheet$bmi)),
  diabetes  = factor(sheet$diabetes_status, levels = c("non-diabetic", "type 2 diabetes", "type 1 diabetes"), labels = c("ND", "T2D", "T1D")),
  ancestry  = droplevels(factor(sheet$ancestry, levels = c("White", "Hispanic", "African American,Black", "Asian"), labels = c("White", "Hispanic", "AfrAmBlack", "Asian"))),
  log_beta  = as.numeric(scale(log(sheet$beta_cells))),
  TGG       = sheet$TGG)

fit <- function(design_formula, tag) {
  dds <- DESeqDataSetFromMatrix(countData = cnt, colData = cd, design = design_formula)
  dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
  dds <- DESeq(dds)
  r <- results(dds, name = "TGG")
  tab <- data.frame(gene = rownames(r), as.data.frame(r), row.names = NULL); tab <- tab[order(tab$pvalue, na.last = TRUE), ]
  fwrite(tab, sprintf("results/DESeq2_TGG_dosage_results_89donors%s_20261206.tsv", tag), sep = "\t")
  saveRDS(dds, sprintf("results/DESeq2_dds_89donors%s_20261206.rds", tag))
}
fit(~ sex + age + bmi + diabetes + log_beta + TGG, "")
fit(~ sex + age + bmi + diabetes + ancestry + log_beta + TGG, "_ancestry")
