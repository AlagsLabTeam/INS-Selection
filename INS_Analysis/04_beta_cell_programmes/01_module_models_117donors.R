#!/usr/bin/env Rscript
# Description
#   β-cell programmes in the 117 donors without a treated library; OLS per module and SNP:
#     INT(module score) ~ INS genotype dosage + age + sex + BMI + diabetes + ancestry
#   dosage = rs3842753-G or rs3842752-A copies (separate models); INT within the 117; BH FDR across
#   the 15 modules per SNP; for rs3842752-A also P without the 3 two-copy donors.
#
# Inputs
#   ../Iset_analysis_4.04_mTORC1_6gene_20261204/results/module_donor_level_donor_table_20261204.csv
#   ../Iset_analysis_4.04_mTORC1_6gene_20261204/results/module_donor_level_results_20261204.csv   (column layout)
#
# Outputs
#   results/module_donor_level_results_117donors_20261205.csv
#   results/module_donor_level_donor_table_117donors_20261205.csv
suppressPackageStartupMessages({ library(data.table) })
args0 <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args0[grep("^--file=", args0)][1])))
proj <- dirname(here); trail <- dirname(proj)
R4 <- file.path(trail, "Iset_analysis_4.04_mTORC1_6gene_20261204", "results")
OUT <- file.path(proj, "results", c("module_donor_level_results_117donors_20261205.csv", "module_donor_level_donor_table_117donors_20261205.csv"))
inverse_normal <- function(x) qnorm((rank(x, ties.method = "average") - 0.375) / (length(x) + 0.25))

d128 <- fread(file.path(R4, "module_donor_level_donor_table_20261204.csv"))
r128 <- fread(file.path(R4, "module_donor_level_results_20261204.csv"))[model == "M2"]
MODS <- sub("_mean$", "", grep("_cell_avg_mean$", names(d128), value = TRUE))
don <- d128[n_treated == 0]
for (m in MODS) don[, (paste0(m, "_INT")) := inverse_normal(get(paste0(m, "_mean")))]
don[, ancestry := factor(ancestry, levels = c("White", "Hispanic", "African American,Black", "Asian"))]

COVS <- c("age", "sex", "bmi", "diabetes", "ancestry")
fit1 <- function(dat, y, snp) {
  m <- lm(as.formula(paste0("`", y, "` ~ ", snp, " + ", paste(COVS, collapse = " + "))), data = dat)
  co <- summary(m)$coefficients[snp, ]; ci <- confint(m)[snp, ]
  data.table(beta = co[[1]], se = co[[2]], ci_low = ci[[1]], ci_high = ci[[2]], p = co[[4]], n = nobs(m))
}
SNP_LABEL <- c(rs3842752_num = "rs3842752-A", rs3842753_num = "rs3842753-G")
res <- rbindlist(lapply(names(SNP_LABEL), function(s) rbindlist(lapply(MODS, function(m) {
  r <- fit1(don, paste0(m, "_INT"), s)
  p2 <- if (s == "rs3842752_num") fit1(don[rs3842752_num < 2], paste0(m, "_INT"), s)$p else NA_real_
  cbind(data.table(model = "M2", unit = "donor (117 donors without a treated library; INT within 117)", covariates = paste(COVS, collapse = " + "),
                   counted_allele = SNP_LABEL[[s]], module = m, snp = s), r,
        data.table(n_dosage_0 = sum(don[[s]] == 0), n_dosage_1 = sum(don[[s]] == 1), n_dosage_2 = sum(don[[s]] == 2), p_without_2copy_donors = p2))
}))))
res[, fdr := p.adjust(p, "BH"), by = snp]
res[, star := fifelse(fdr < 0.05, "*", "")]
setcolorder(res, c(setdiff(names(r128), "star"), "star", "p_without_2copy_donors"))

fwrite(res, OUT[1])
out <- copy(don); out[, ancestry := as.character(ancestry)]
setcolorder(out, names(d128))
fwrite(out, OUT[2])
