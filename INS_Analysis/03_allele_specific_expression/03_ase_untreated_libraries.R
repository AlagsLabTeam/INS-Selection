#!/usr/bin/env Rscript
# Description
#   ASE sensitivity analysis in untreated libraries (WASP counts):
#     each class vs 0.5:   cbind(y, n - y) ~ 1 + (1 | donor)
#   with a donor sign-flip permutation test on the mean donor log-odds (exact when 2^m <= 10,000).
#
# Inputs
#   results/sample_counts_ratios_20261119.tsv
#
# Outputs
#   results/untreated_class_vs_half_20261122.tsv
setwd("/nfs/roberts/pi/pi_da749/pn269/Islet_Project/ASE_Class_Analysis_20261119")
source("scripts/class_models_lib.R")
IN <- "results/sample_counts_ratios_20261119.tsv"
OUT <- "results/untreated_class_vs_half_20261122.tsv"
set.seed(20261119); NPERM <- 10000L

d <- read_counts(IN, "wasp")
d <- droplevels(d[treatment == "no_treatment"])
dl <- donor_logodds(copy(d))
res <- list()
for (k in c("A", "B", "C")) {
  r <- fit_vs_half(d[class == k])
  x <- dl[class == k]$lo; m <- length(x); obs <- mean(x)
  if (2^m <= NPERM) {
    signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), m)))
    st <- as.vector(signs %*% x) / m; exact <- TRUE
    p <- mean(abs(st) >= abs(obs) - 1e-12)
  } else {
    st <- replicate(NPERM, mean(x * sample(c(-1, 1), m, TRUE))); exact <- FALSE
    p <- (1 + sum(abs(st) >= abs(obs) - 1e-12)) / (1 + NPERM)
  }
  res[[k]] <- cbind(data.table(subset = "untreated (no_treatment)", version = "wasp", class = k,
                               ratio_name = d[class == k]$ratio_name[1]), r,
                    data.table(perm_n_donors = m, perm_stat_mean_donor_logodds = obs, perm_p = p,
                               perm_n = if (exact) 2^m else NPERM, perm_exact = exact))
}
out <- rbindlist(res)
fwrite(out, OUT, sep = "\t")
