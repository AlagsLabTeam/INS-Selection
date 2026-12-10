#!/usr/bin/env Rscript
# Description
#   Antioxidant defence (7 and 6 genes) against 1,000 random gene sets of the same size, 89 donors.
#   Set score = mean of log2(DESeq2-normalised count + 1) over the set genes; each random gene is drawn
#   from the expression decile of the gene it replaces (set genes excluded). Per set:
#     INT(set score) ~ TGG dosage + age + sex + BMI + diabetes + ancestry
#   Two-sided empirical P = (1 + #|β_random - median| >= |β_observed - median|) / (B + 1).
#
# Inputs
#   results/DESeq2_dds_89donors_20261206.rds
#   ../Iset_analysis_4.10_Fig4_117donors_20261205/results/module_donor_level_donor_table_117donors_20261205.csv
#
# Outputs
#   results/module_competitive_{summary,random_betas}_89donors_20261206.csv
suppressPackageStartupMessages({library(data.table); library(DESeq2)})
OUT <- sprintf("results/module_competitive_%s_89donors_20261206.csv", c("summary", "random_betas"))
B <- 1000; set.seed(20261206)
AO7 <- c("NFE2L2", "HMOX1", "SOD1", "SOD2", "CAT", "GCLC", "TXNRD1"); AO6 <- setdiff(AO7, "SOD2")
inverse_normal <- function(x) qnorm((rank(x, ties.method = "average") - 0.375) / (length(x) + 0.25))

dds <- readRDS("results/DESeq2_dds_89donors_20261206.rds")
le <- log2(counts(dds, normalized = TRUE) + 1)
don <- fread("../Iset_analysis_4.10_Fig4_117donors_20261205/results/module_donor_level_donor_table_117donors_20261205.csv")
don <- don[match(colnames(le), donor)]
don[, TGG := rs3842753_num]
don[, ancestry := factor(ancestry, levels = c("White", "Hispanic", "African American,Black", "Asian"))]
X <- model.matrix(~ TGG + age + sex + bmi + diabetes + ancestry, data = don)
fitm <- function(Y) {               # Y: donors x sets (INT scores); returns beta, se and P of the TGG term
  q <- qr(X); cf <- qr.coef(q, Y); rs <- qr.resid(q, Y); df <- nrow(Y) - q$rank
  xtxi <- chol2inv(qr.R(q))[2, 2]; se <- sqrt(colSums(rs^2) / df * xtxi)
  b <- if (is.matrix(cf)) cf[2, ] else cf[2]; list(beta = b, se = se, p = 2 * pt(-abs(b / se), df))
}
score <- function(g) inverse_normal(colMeans(le[g, , drop = FALSE]))

gm <- rowMeans(le); bin <- cut(rank(gm, ties.method = "first"), breaks = quantile(seq_along(gm), 0:10 / 10), include.lowest = TRUE, labels = FALSE); names(bin) <- names(gm)
pool <- split(setdiff(names(gm), AO7), bin[setdiff(names(gm), AO7)])
draw <- function(g) vapply(g, function(x) { p <- pool[[bin[[x]]]]; sample(p, 1) }, "")
summ <- list(); rnd <- list()
for (sn in c("antioxidant_7genes", "antioxidant_6genes_noSOD2")) {
  g <- if (sn == "antioxidant_7genes") AO7 else AO6
  sets <- replicate(B, { repeat { r <- draw(g); if (!anyDuplicated(r)) break }; r }, simplify = FALSE)
  Y <- sapply(sets, score); yo <- score(g)
  fo <- fitm(matrix(yo)); fr <- fitm(Y); md <- median(fr$beta)
  summ[[length(summ) + 1]] <- data.table(set = sn, term = "TGG copy (AAT reference)", n_donors = 89, B = B, observed_beta = fo$beta, observed_se = fo$se, observed_P = fo$p,
    random_beta_median = md, random_beta_mean = mean(fr$beta), random_beta_q025 = quantile(fr$beta, 0.025), random_beta_q975 = quantile(fr$beta, 0.975),
    share_random_P_lt_0.05 = mean(fr$p < 0.05), percentile_observed = 100 * mean(fr$beta < fo$beta),
    empirical_P_two_sided = (1 + sum(abs(fr$beta - md) >= abs(fo$beta - md))) / (B + 1))
  rnd[[length(rnd) + 1]] <- data.table(set = sn, iter = seq_len(B), genes = vapply(sets, paste, "", collapse = ";"), beta = fr$beta, P = fr$p)
}
summ <- rbindlist(summ); rnd <- rbindlist(rnd)
fwrite(summ, OUT[1]); fwrite(rnd, OUT[2])
