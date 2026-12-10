#!/usr/bin/env Rscript
# Description
#   β-cell programmes in the 89 donors without an AGT haplotype (primary, Fig. 4b,c); OLS per module:
#     INT(module score) ~ TGG dosage + age + sex + BMI + diabetes + ancestry   (AAT reference)
#   INT = rank-based inverse normal transform (Blom) within the 89; module score = mean of the
#   donor's library scores; BH FDR across the 15 modules.
#
# Inputs
#   ../Iset_analysis_4.10_Fig4_117donors_20261205/results/module_donor_level_donor_table_117donors_20261205.csv
#   ../Iset_analysis_4.10_Fig4_117donors_20261205/results/module_donor_level_results_117donors_20261205.csv   (column layout)
#
# Outputs
#   results/module_donor_level_results_89donors_7genes_20261206.csv
#   results/module_donor_level_donor_table_89donors_7genes_20261206.csv
suppressPackageStartupMessages(library(data.table))
P410 <- "../Iset_analysis_4.10_Fig4_117donors_20261205/results"
OUT <- file.path("results", c("module_donor_level_results_89donors_7genes_20261206.csv", "module_donor_level_donor_table_89donors_7genes_20261206.csv"))
inverse_normal <- function(x) qnorm((rank(x, ties.method = "average") - 0.375) / (length(x) + 0.25))

d117 <- fread(file.path(P410, "module_donor_level_donor_table_117donors_20261205.csv"))
r117 <- fread(file.path(P410, "module_donor_level_results_117donors_20261205.csv"))
MODS <- sub("_mean$", "", grep("_cell_avg_mean$", names(d117), value = TRUE))
don <- d117[rs3842753_num + rs3842752_num == 2]
n753 <- as.integer(table(factor(don$rs3842753_num, 0:2)))
for (m in MODS) don[, (paste0(m, "_INT")) := inverse_normal(get(paste0(m, "_mean")))]
don[, ancestry := factor(ancestry, levels = c("White", "Hispanic", "African American,Black", "Asian"))]

COVS <- c("age", "sex", "bmi", "diabetes", "ancestry")
res <- rbindlist(lapply(MODS, function(m) {
  mm <- lm(as.formula(paste0("`", m, "_INT` ~ rs3842753_num + ", paste(COVS, collapse = " + "))), data = don)
  co <- summary(mm)$coefficients["rs3842753_num", ]; ci <- confint(mm)["rs3842753_num", ]
  data.table(model = "M2", unit = "donor (89 donors: no treated library, no AGT haplotype; INT within 89)", covariates = paste(COVS, collapse = " + "),
             counted_allele = "TGG copy (rs3842753-G; AAT reference)", module = m, snp = "rs3842753_num",
             beta = co[[1]], se = co[[2]], ci_low = ci[[1]], ci_high = ci[[2]], p = co[[4]], n = nobs(mm),
             n_dosage_0 = n753[1], n_dosage_1 = n753[2], n_dosage_2 = n753[3])
}))
res[, fdr := p.adjust(p, "BH")][, star := fifelse(fdr < 0.05, "*", "")][, p_without_2copy_donors := NA_real_]
setcolorder(res, names(r117))
fwrite(res, OUT[1])
out <- copy(don); out[, ancestry := as.character(ancestry)]; setcolorder(out, names(d117))
fwrite(out, OUT[2])
