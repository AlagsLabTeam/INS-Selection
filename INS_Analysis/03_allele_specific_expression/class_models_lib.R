# Description
#   Functions shared by the ASE class models: beta-binomial fits (glmmTMB, logit link; donor random
#   intercept when there are >= 2 donors), class vs 0.5, class contrasts and donor log-odds.
#   Class log-odds: A = log(G-G / T-G), B = log(T-A / T-G), C = log(G-G / T-A).
#
# Inputs
#   none (sourced by 01_ase_class_ratio_models.R, 02_ase_sensitivity_subsets.R and 03_ase_untreated_libraries.R)
#
# Outputs
#   none
suppressPackageStartupMessages({ library(glmmTMB); library(data.table) })

read_counts <- function(path, ver) {
  d <- fread(path, sep = "\t")
  d <- d[d$version == ver & d$in_models == TRUE]
  d[, class := factor(class, levels = c("A", "B", "C"))]
  d[, donor := factor(donor)]
  d[, diabetes_status := ifelse(is.na(diabetes_status) | diabetes_status %in% c("", "NA"), NA_character_, diabetes_status)]
  d[, ethnicity := ifelse(is.na(ethnicity) | ethnicity %in% c("", "NA"), NA_character_, ethnicity)]
  d[]
}

# fit, collecting warnings; returns list(fit, warnings) or list(NULL, error)
safe_fit <- function(formula, data) {
  w <- character(0)
  f <- withCallingHandlers(
    tryCatch(glmmTMB(formula, data = data, family = betabinomial(link = "logit")),
             error = function(e) structure(conditionMessage(e), class = "fit_error")),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  if (inherits(f, "fit_error")) return(list(fit = NULL, msg = paste("ERROR:", f)))
  pd <- tryCatch(isTRUE(f$sdr$pdHess), error = function(e) FALSE)
  if (!pd) w <- c(w, "non-positive-definite Hessian")
  list(fit = f, msg = paste(unique(w), collapse = " | "))
}

re_formula <- function(d) if (nlevels(droplevels(d$donor)) >= 2) "+ (1 | donor)" else ""

# one class against 0.5: cbind(y, n - y) ~ 1 + (1 | donor)
fit_vs_half <- function(d) {
  d <- droplevels(d)
  out <- data.table(n_samples = nrow(d), n_donors = nlevels(d$donor), median_ratio = median(d$ratio),
                    logit_est = NA_real_, se = NA_real_, mean_ratio = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_,
                    p_wald = NA_real_, p_lrt = NA_real_, re_sd = NA_real_, phi = NA_real_, random_effect = re_formula(d) != "",
                    note = "")
  if (nrow(d) < 2) { out$note <- "not estimable (1 sample)"; return(out) }
  r1 <- safe_fit(as.formula(paste("cbind(y, n - y) ~ 1", re_formula(d))), d)
  if (is.null(r1$fit)) { out$note <- r1$msg; return(out) }
  cf <- summary(r1$fit)$coefficients$cond
  est <- cf[1, 1]; se <- cf[1, 2]
  out$logit_est <- est; out$se <- se; out$mean_ratio <- plogis(est)
  out$ci_lo <- plogis(est - 1.96 * se); out$ci_hi <- plogis(est + 1.96 * se)
  out$p_wald <- 2 * pnorm(-abs(est / se))
  out$phi <- sigma(r1$fit)
  if (out$random_effect) out$re_sd <- sqrt(as.numeric(VarCorr(r1$fit)$cond$donor))
  r0 <- safe_fit(as.formula(paste("cbind(y, n - y) ~ 0", re_formula(d))), d)
  if (!is.null(r0$fit)) out$p_lrt <- pchisq(2 * (as.numeric(logLik(r1$fit)) - as.numeric(logLik(r0$fit))), 1, lower.tail = FALSE)
  out$note <- r1$msg
  out
}

# class comparison: cbind(y, n - y) ~ class (+ covariates) + (1 | donor); contrasts on the log-odds scale
CONTRASTS <- list("A - C" = c(0, 0, -1), "A - B" = c(0, -1, 0), "B - C" = c(0, 1, -1),
                  "additive: C - (A - B)" = c(1, 1, 1))
fit_classes <- function(d, covars = character(0)) {
  d <- droplevels(d)
  if (length(covars)) d <- d[complete.cases(d[, ..covars])]
  d <- droplevels(d)
  if (nlevels(d$class) < 3 || !all(levels(d$class) == c("A", "B", "C"))) return(NULL)
  rhs <- paste(c("class", covars), collapse = " + ")
  r <- safe_fit(as.formula(paste("cbind(y, n - y) ~", rhs, re_formula(d))), d)
  if (is.null(r$fit)) return(data.table(contrast = names(CONTRASTS), note = r$msg))
  b <- fixef(r$fit)$cond; V <- vcov(r$fit)$cond
  rows <- lapply(names(CONTRASTS), function(k) {
    L <- numeric(length(b)); L[1:3] <- CONTRASTS[[k]]
    est <- sum(L * b); se <- sqrt(as.numeric(t(L) %*% V %*% L))
    data.table(contrast = k, estimate = est, se = se, ci_lo = est - 1.96 * se, ci_hi = est + 1.96 * se,
               p = 2 * pnorm(-abs(est / se)))
  })
  out <- rbindlist(rows)
  out[, `:=`(n_samples = nrow(d), n_donors = nlevels(d$donor),
             n_A = sum(d$class == "A"), n_B = sum(d$class == "B"), n_C = sum(d$class == "C"),
             covariates = paste(covars, collapse = " + "), note = r$msg)]
  attr(out, "fit") <- r$fit
  out
}

# donor-level statistic for permutation: mean over donors of (mean over that donor's samples of sample log-odds)
donor_logodds <- function(d) {
  d[, lo := log((y + 0.5) / (n - y + 0.5))]
  d[, .(lo = mean(lo)), by = .(donor, class)]
}
