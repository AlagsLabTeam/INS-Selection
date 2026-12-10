#!/usr/bin/env Rscript
# Description
#   ASE sensitivity analyses (WASP counts) in subsets: non-diabetic; >= 1,000 beta-cell molecules;
#   each ethnicity; each diabetes status.
#     each class vs 0.5:   cbind(y, n - y) ~ 1 + (1 | donor)
#     class contrasts:     cbind(y, n - y) ~ class + (1 | donor)   (when all three classes are present)
#
# Inputs
#   results/sample_counts_ratios_20261119.tsv
#
# Outputs
#   results/sensitivity_class_vs_half_20261119.tsv
#   results/sensitivity_class_contrasts_20261119.tsv
setwd("/nfs/roberts/pi/pi_da749/pn269/Islet_Project/ASE_Class_Analysis_20261119")
source("scripts/class_models_lib.R")
d <- read_counts("results/sample_counts_ratios_20261119.tsv", "wasp")
subsets <- list("all samples (primary)" = d,
                "non-diabetic only" = d[diabetes_status == "non-diabetic"],
                ">= 1,000 beta-cell molecules" = d[n >= 1000])
for (e in sort(unique(na.omit(d$ethnicity)))) subsets[[paste("ethnicity:", e)]] <- d[ethnicity == e]
for (s in sort(unique(na.omit(d$diabetes_status)))) subsets[[paste("diabetes status:", s)]] <- d[diabetes_status == s]
vh <- list(); ct <- list()
for (nm in names(subsets)) {
  x <- subsets[[nm]]
  for (k in c("A", "B", "C")) {
    xk <- x[class == k]
    if (nrow(xk) == 0) { vh[[length(vh) + 1]] <- data.table(subset = nm, class = k, n_samples = 0L, n_donors = 0L, note = "no samples"); next }
    vh[[length(vh) + 1]] <- cbind(data.table(subset = nm, class = k), fit_vs_half(xk))
  }
  r <- fit_classes(x)
  if (is.null(r)) ct[[length(ct) + 1]] <- data.table(subset = nm, note = "not all three classes present")
  else ct[[length(ct) + 1]] <- cbind(data.table(subset = nm), r)
}
fwrite(rbindlist(vh, fill = TRUE), "results/sensitivity_class_vs_half_20261119.tsv", sep = "\t")
fwrite(rbindlist(ct, fill = TRUE), "results/sensitivity_class_contrasts_20261119.tsv", sep = "\t")
