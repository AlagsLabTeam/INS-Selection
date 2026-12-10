#!/usr/bin/env Rscript
# Description
#   Antioxidant defence, leave-one-gene-out sensitivity analysis in the 89 donors. The score is
#   recomputed without each of its 7 genes in turn and refitted:
#     INT(score) ~ TGG dosage + age + sex + BMI + diabetes + ancestry   (AAT reference)
#   BH FDR across the 15 modules, with the recomputed score in place of the 7-gene score.
#
# Inputs
#   ../Iset_analysis_4.10_Fig4_117donors_20261205/results/module_donor_level_donor_table_117donors_20261205.csv
#   ../Iset_analysis_4.04_mTORC1_6gene_20261204/results/Beta_Cell_Sample_Module_Gene_Means_20261204.csv
#   ../Iset_analysis_4.04_mTORC1_6gene_20261204/results/Beta_Cell_Module_Gene_Sets_20261204.csv
#
# Outputs
#   results/antioxidant_leave_one_out_89donors_20261206.csv
#   results/module_effects_15_89donors_20261206.csv
#   results/donor_set_89donors_20261206.csv
suppressPackageStartupMessages(library(data.table))
R4 <- "../Iset_analysis_4.04_mTORC1_6gene_20261204/results"
OUT <- file.path("results", c("antioxidant_leave_one_out_89donors_20261206.csv", "module_effects_15_89donors_20261206.csv",
                              "donor_set_89donors_20261206.csv"))
INT <- function(x) qnorm((rank(x, ties.method = "average") - 0.375) / (length(x) + 0.25))
COV <- "age + sex + bmi + diabetes + ancestry"

don <- fread("../Iset_analysis_4.10_Fig4_117donors_20261205/results/module_donor_level_donor_table_117donors_20261205.csv")
don <- don[rs3842753_num + rs3842752_num == 2]
don[, TGG := rs3842753_num]; don[, AAT := rs3842752_num]
don[, ancestry := factor(ancestry, levels = c("White", "Hispanic", "African American,Black", "Asian"))]

gs <- fread(file.path(R4, "Beta_Cell_Module_Gene_Sets_20261204.csv"))
G7 <- gs[module == "oxidative_stress" & mapped == TRUE, gene]
gm <- fread(file.path(R4, "Beta_Cell_Sample_Module_Gene_Means_20261204.csv"))
X <- as.matrix(gm[, ..G7]); rownames(X) <- gm$samples
SC <- c(all_7_genes = "none", setNames(G7, paste0("without_", G7)))
libscore <- sapply(SC, function(g) rowMeans(X[, setdiff(G7, g), drop = FALSE]))
libs <- strsplit(don$libraries, ";", fixed = TRUE)
dsc <- t(sapply(libs, function(l) colMeans(libscore[l, , drop = FALSE])))

fit <- function(y) { d <- copy(don); d$y <- INT(y); m <- lm(as.formula(paste("y ~ TGG +", COV)), data = d)
  co <- summary(m)$coefficients["TGG", ]; ci <- confint(m)["TGG", ]
  data.table(beta = co[[1]], se = co[[2]], ci_low = ci[[1]], ci_high = ci[[2]], P = co[[4]], n = nobs(m), df = m$df.residual) }
MODS <- sub("_cell_avg_mean$", "", grep("_cell_avg_mean$", names(don), value = TRUE))
me <- rbindlist(lapply(MODS, function(m) cbind(module = m, fit(don[[paste0(m, "_cell_avg_mean")]]))))
me[, FDR_BH_15 := p.adjust(P, "BH")]
other_p <- me[module != "oxidative_stress", P]
lo <- rbindlist(lapply(names(SC), function(s) { f <- fit(dsc[, s])
  cbind(score = s, gene_left_out = SC[[s]], genes = paste(setdiff(G7, SC[[s]]), collapse = ";"), n_genes = length(setdiff(G7, SC[[s]])), f,
        FDR_BH_15 = p.adjust(c(f$P, other_p), "BH")[1]) }))
full <- lo[score == "all_7_genes"]
lo[, beta_change_vs_7genes := beta - full$beta]; lo[, beta_pct_of_7genes := 100 * beta / full$beta]
fwrite(lo, OUT[1]); fwrite(me, OUT[2])
fwrite(don[, .(donor, haplotype_pair, TGG, AAT, ancestry, diabetes, sex, age, bmi, n_libraries)], OUT[3])
