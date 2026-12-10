#!/usr/bin/env Rscript
# Description
#   ASE class models: beta-binomial (glmmTMB, logit link); y/n = allele fraction of the class.
#     each class vs 0.5:   cbind(y, n - y) ~ 1 + (1 | donor)
#     class contrasts:     cbind(y, n - y) ~ class + (1 | donor);  A - C, A - B, B - C
#     adjusted:            cbind(y, n - y) ~ class + diabetes_status + ethnicity + (1 | donor)
#     additivity:          C - (A - B) = 0  (delta method; donor bootstrap, 1,000)
#   Donor-level permutation tests on the mean donor log-odds (sign flips; class-label shuffles,
#   10,000). Fitted to WASP-filtered (primary) and uncorrected counts.
#
# Inputs
#   results/sample_counts_ratios_20261119.tsv
#
# Outputs
#   results/model_class_vs_half_20261119.tsv
#   results/model_class_contrasts_20261119.tsv
#   results/model_permutation_20261119.tsv
#   results/model_additive_check_20261119.tsv
setwd("/nfs/roberts/pi/pi_da749/pn269/Islet_Project/ASE_Class_Analysis_20261119")
source("scripts/class_models_lib.R")
IN <- "results/sample_counts_ratios_20261119.tsv"
set.seed(20261119)
NPERM <- as.integer(Sys.getenv("NPERM", "10000")); NBOOT <- as.integer(Sys.getenv("NBOOT", "1000"))
OUT <- Sys.getenv("OUTDIR", "results")

vs_half <- list(); contr <- list(); perm <- list(); addv <- list()
for (v in c("wasp", "uncorrected")) {
  d <- read_counts(IN, v)
  # 1. each class vs 0.5
  for (k in c("A", "B", "C")) {
    r <- fit_vs_half(d[class == k])
    vs_half[[length(vs_half) + 1]] <- cbind(data.table(version = v, class = k, ratio_name = d[class == k]$ratio_name[1]), r)
  }
  # 2 + 4. class comparison, unadjusted and adjusted
  cu <- fit_classes(d)
  ca <- fit_classes(d, c("diabetes_status", "ethnicity"))
  contr[[length(contr) + 1]] <- cbind(data.table(version = v, model = "unadjusted"), cu)
  contr[[length(contr) + 1]] <- cbind(data.table(version = v, model = "adjusted"), ca)

  # 3. permutation
  dl <- donor_logodds(copy(d))
  for (k in c("A", "B", "C")) {
    x <- dl[class == k]$lo; m <- length(x); obs <- mean(x)
    if (2^m <= NPERM) {
      signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), m)))
      st <- as.vector(signs %*% x) / m; exact <- TRUE
      p <- mean(abs(st) >= abs(obs) - 1e-12)
    } else {
      st <- replicate(NPERM, mean(x * sample(c(-1, 1), m, TRUE))); exact <- FALSE
      p <- (1 + sum(abs(st) >= abs(obs) - 1e-12)) / (1 + NPERM)
    }
    perm[[length(perm) + 1]] <- data.table(version = v, test = paste0(k, " vs 0.5"), n_donors = m,
                                           stat_mean_donor_logodds = obs, perm_p = p,
                                           n_perm = if (exact) 2^m else NPERM, exact = exact)
  }
  for (pr in list(c("A", "C"), c("A", "B"), c("B", "C"))) {
    s <- dl[class %in% pr]; lab <- s$class; obs <- mean(s$lo[lab == pr[1]]) - mean(s$lo[lab == pr[2]])
    st <- replicate(NPERM, { l <- sample(lab); mean(s$lo[l == pr[1]]) - mean(s$lo[l == pr[2]]) })
    perm[[length(perm) + 1]] <- data.table(version = v, test = paste(pr[1], "-", pr[2]), n_donors = nrow(s),
                                           stat_mean_donor_logodds = obs,
                                           perm_p = (1 + sum(abs(st) >= abs(obs) - 1e-12)) / (1 + NPERM),
                                           n_perm = NPERM, exact = FALSE)
  }

  # 5. additive check: delta method (from cu) + donor bootstrap within class
  a <- cu[contrast == "additive: C - (A - B)"]
  donors_by_class <- split(as.character(unique(d[, .(donor, class)])$donor), unique(d[, .(donor, class)])$class)
  bt <- numeric(0); nfail <- 0
  for (i in seq_len(NBOOT)) {
    pick <- unlist(lapply(donors_by_class, function(x) sample(x, length(x), replace = TRUE)))
    db <- rbindlist(lapply(seq_along(pick), function(j) { z <- d[donor == pick[j]]; z[, donor := paste0(pick[j], "_b", j)]; z }))
    db[, donor := factor(donor)]
    r <- tryCatch(suppressWarnings(fit_classes(db)), error = function(e) NULL)
    if (is.null(r) || !"estimate" %in% names(r) || is.na(r[contrast == "additive: C - (A - B)"]$estimate)) { nfail <- nfail + 1; next }
    bt <- c(bt, r[contrast == "additive: C - (A - B)"]$estimate)
  }
  addv[[length(addv) + 1]] <- data.table(version = v, estimate = a$estimate, se = a$se, delta_ci_lo = a$ci_lo,
                                         delta_ci_hi = a$ci_hi, p = a$p,
                                         boot_ci_lo = unname(quantile(bt, 0.025)), boot_ci_hi = unname(quantile(bt, 0.975)),
                                         boot_ok = length(bt), boot_failed = nfail)
}
fwrite(rbindlist(vs_half, fill = TRUE), file.path(OUT, "model_class_vs_half_20261119.tsv"), sep = "\t")
fwrite(rbindlist(contr, fill = TRUE), file.path(OUT, "model_class_contrasts_20261119.tsv"), sep = "\t")
fwrite(rbindlist(perm), file.path(OUT, "model_permutation_20261119.tsv"), sep = "\t")
fwrite(rbindlist(addv), file.path(OUT, "model_additive_check_20261119.tsv"), sep = "\t")
