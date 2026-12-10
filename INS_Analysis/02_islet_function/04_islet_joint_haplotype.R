# Description
#   Islet function, joint haplotype model (Fig. 3); OLS per phenotype:
#     standardized functional phenotype ~ TGG dosage + AAT dosage + age + sex + BMI + HbA1c
#   TGG = rs3842753-G copies, AAT = rs3842752-A copies, AGT reference; TGG - AAT contrast from the
#   same fit. Also fitted with the fully adjusted covariates (+ race + isolation center + culture
#   time + transit time) and as single-SNP models. HC3 standard errors as a robustness check;
#   BH FDR within each endpoint family and globally, per term.
#
# Inputs
#   ../Iset_analysis_4.06_20261117/results/stanford_functional_donor_level_dataset_20261117.csv
#
# Outputs
#   results/Fig3_marginal_joint_haplotype_results_20261210.csv
#   results/Fig3_marginal_joint_haplotype_diagnostics_20261210.csv

set.seed(20261109)

suppressPackageStartupMessages({
  library(broom); library(car); library(dplyr); library(lmtest); library(purrr)
  library(readr); library(sandwich); library(tibble); library(tidyr)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_file <- normalizePath(sub("^--file=", "", args_all[grep("^--file=", args_all)][1]), mustWork = TRUE)
proj <- dirname(dirname(script_file))
trail <- dirname(proj)
src_dir <- file.path(trail, "Iset_analysis_4.06_20261117", "results")
result_dir <- file.path(proj, "results")

safe_z <- function(x) {                       # unchanged from 4.06
  x_sd <- sd(x, na.rm = TRUE)
  if (is.na(x_sd) || x_sd == 0) return(rep(NA_real_, length(x)))
  as.numeric((x - mean(x, na.rm = TRUE)) / x_sd)
}

functional_data <- read_csv(file.path(src_dir, "stanford_functional_donor_level_dataset_20261117.csv"),
                            show_col_types = FALSE)

outcome_map <- tribble(                       # unchanged from 4.06
  ~endpoint_family, ~endpoint_label, ~outcome_raw,
  "insulin_secretion", "basal_insulin_secretion", "ins_basal_ng_ieq",
  "insulin_secretion", "first_phase_gsis", "ins_1st_auc_ng_ieq",
  "insulin_secretion", "second_phase_gsis", "ins_2nd_auc_ng_ieq",
  "insulin_secretion", "total_gsis", "ins_g_16_7_auc_ng_ieq",
  "insulin_secretion", "glucose_stimulation_index", "ins_g_16_7_si",
  "insulin_secretion", "ibmx_potentiated_insulin_secretion", "ins_g_16_7_ibmx_100_auc_ng_ieq",
  "insulin_secretion", "ibmx_stimulation_index", "ins_g_16_7_ibmx_100_si",
  "insulin_secretion", "kcl_stimulated_insulin_secretion", "ins_kcl_20_auc_ng_ieq",
  "insulin_secretion", "kcl_stimulation_index", "ins_kcl_20_si",
  "hormone_content", "insulin_content", "islet_insulin_content_ng_ieq",
  "hormone_content", "glucagon_content", "islet_glucagon_content_pg_ieq",
  "endocrine_composition", "beta_cell_percentage", "beta_cells",
  "endocrine_composition", "alpha_cell_percentage", "alpha_cells",
  "endocrine_composition", "delta_cell_percentage", "delta_cells",
  "glucagon_secretion", "basal_glucagon_secretion", "gcg_basal_pg_ieq",
  "glucagon_secretion", "glucose_suppressed_glucagon_secretion", "gcg_g_16_7_auc_pg_ieq",
  "glucagon_secretion", "glucagon_inhibition_index", "gcg_g_16_7_ii",
  "glucagon_secretion", "ibmx_potentiated_glucagon_secretion", "gcg_g_16_7_ibmx_100_auc_pg_ieq",
  "glucagon_secretion", "low_glucose_adrenaline_stimulated_glucagon_secretion", "gcg_g_1_7_epi_1_auc_pg_ieq",
  "glucagon_secretion", "kcl_stimulated_glucagon_secretion", "gcg_kcl_20_auc_pg_ieq"
)

covariate_sets <- list(
  primary = list(continuous = c("age", "bmi", "hba1c"), categorical = "sex",
                 covariates = c("age", "sex", "bmi", "hba1c"), suffix = "_primary_adjusted_z"),
  fully_adjusted = list(continuous = c("age", "bmi", "hba1c", "culture_time_hours", "transit_time_hours"),
                        categorical = c("sex", "race", "center"),
                        covariates = c("age", "sex", "bmi", "hba1c", "race", "center",
                                       "culture_time_hours", "transit_time_hours"),
                        suffix = "_fully_adjusted_z")
)
model_sets <- list(marginal_rs3842753 = "rs3842753_dosage", marginal_rs3842752 = "rs3842752_dosage",
                   joint = c("rs3842753_dosage", "rs3842752_dosage"))
TERM_HAP <- c(rs3842753_dosage = "TGG", rs3842752_dosage = "AAT")
CONTRAST <- c(marginal = c(rs3842753_dosage = "rs3842753-G vs T allele (TGG vs pooled AAT + AGT)",
                           rs3842752_dosage = "rs3842752-A vs G allele (AAT vs pooled TGG + AGT)"),
              joint = c(rs3842753_dosage = "TGG vs AGT", rs3842752_dosage = "AAT vs AGT",
                        TGG_minus_AAT = "TGG vs AAT"))

adjusted_vif <- function(fit) {               # unchanged from 4.06
  v <- tryCatch(suppressWarnings(car::vif(fit)), error = function(e) NA_real_)
  if (length(v) == 1 && is.na(v)) return(NA_real_)
  if (is.matrix(v)) return(max(v[, "GVIF^(1/(2*Df))"], na.rm = TRUE))
  max(v, na.rm = TRUE)
}
term_vif <- function(fit, term) {
  v <- tryCatch(suppressWarnings(car::vif(fit)), error = function(e) NULL)
  if (is.null(v)) return(NA_real_)
  if (is.matrix(v)) return(unname(v[term, "GVIF"]))
  unname(v[[term]])
}

fit_one <- function(cs_name, model_name, endpoint_family, endpoint_label, outcome_raw) {
  cs <- covariate_sets[[cs_name]]; predictors <- model_sets[[model_name]]
  outcome <- paste0(outcome_raw, cs$suffix)
  md <- functional_data %>%
    mutate(across(all_of(cs$continuous), safe_z), across(all_of(cs$categorical), factor))
  md[[outcome]] <- safe_z(md[[outcome_raw]])
  # complete cases on outcome, covariates and BOTH dosages (dosages have no missing values, so the
  # donor set is the same in marginal and joint fits)
  analysis_data <- md %>%
    select(all_of(c(outcome, "rs3842753_dosage", "rs3842752_dosage", cs$covariates))) %>%
    drop_na() %>% droplevels()
  fit <- lm(reformulate(c(predictors, cs$covariates), response = outcome), data = analysis_data)
  td <- tidy(fit, conf.int = TRUE); gl <- glance(fit)
  V <- vcov(fit); Vh <- sandwich::vcovHC(fit, type = "HC3")
  rob <- lmtest::coeftest(fit, vcov. = Vh)
  df_res <- df.residual(fit); tcrit <- qt(0.975, df_res)
  model_type <- if (model_name == "joint") "joint" else "marginal"
  rows <- map_dfr(predictors, function(p) {
    co <- td[td$term == p, ]
    tibble(term = p, haplotype_term = TERM_HAP[[p]], comparison = CONTRAST[[paste0(model_type, ".", p)]],
           beta = co$estimate, std_error = co$std.error, conf_low = co$conf.low, conf_high = co$conf.high,
           p_value = co$p.value, hc3_std_error = rob[p, "Std. Error"],
           hc3_conf_low = co$estimate - tcrit * rob[p, "Std. Error"],
           hc3_conf_high = co$estimate + tcrit * rob[p, "Std. Error"], hc3_p_value = rob[p, "Pr(>|t|)"],
           term_vif = term_vif(fit, p))
  })
  if (model_name == "joint") {
    L <- setNames(c(1, -1), c("rs3842753_dosage", "rs3842752_dosage"))
    est <- sum(L * coef(fit)[names(L)])
    se <- sqrt(drop(t(L) %*% V[names(L), names(L)] %*% L))
    seh <- sqrt(drop(t(L) %*% Vh[names(L), names(L)] %*% L))
    rows <- bind_rows(rows, tibble(
      term = "TGG_minus_AAT", haplotype_term = "TGG - AAT", comparison = CONTRAST[["joint.TGG_minus_AAT"]],
      beta = est, std_error = se, conf_low = est - tcrit * se, conf_high = est + tcrit * se,
      p_value = 2 * pt(-abs(est / se), df_res), hc3_std_error = seh,
      hc3_conf_low = est - tcrit * seh, hc3_conf_high = est + tcrit * seh,
      hc3_p_value = 2 * pt(-abs(est / seh), df_res), term_vif = NA_real_))
  }
  bp <- lmtest::bptest(fit); sh <- shapiro.test(residuals(fit)); ck <- cooks.distance(fit)
  res <- rows %>% mutate(model = model_type, model_formula_terms = paste(predictors, collapse = " + "),
                         covariate_model = cs_name, endpoint_family = endpoint_family,
                         endpoint_label = endpoint_label, outcome_raw = outcome_raw, outcome = outcome,
                         n = nrow(analysis_data), residual_df = df_res,
                         r_squared = gl$r.squared, adj_r_squared = gl$adj.r.squared)
  dia <- tibble(model = model_type, model_formula_terms = paste(predictors, collapse = " + "),
                covariate_model = cs_name, endpoint_family = endpoint_family, endpoint_label = endpoint_label,
                n = nrow(analysis_data), model_rank = fit$rank, model_columns = ncol(model.matrix(fit)),
                rank_deficient = fit$rank < ncol(model.matrix(fit)), max_adjusted_vif = adjusted_vif(fit),
                condition_number = kappa(model.matrix(fit), exact = TRUE),
                shapiro_w = unname(sh$statistic), shapiro_p_value = sh$p.value,
                breusch_pagan_statistic = unname(bp$statistic), breusch_pagan_df = unname(bp$parameter),
                breusch_pagan_p_value = bp$p.value, max_cooks_distance = max(ck, na.rm = TRUE),
                influential_n_4_over_n = sum(ck > 4 / nrow(analysis_data)))
  list(result = res, diagnostics = dia)
}

grid <- crossing(cs_name = names(covariate_sets), model_name = names(model_sets), outcome_map)
fits <- pmap(grid, fit_one)
res <- bind_rows(map(fits, "result"))
dia <- bind_rows(map(fits, "diagnostics"))

# ---- FDR: within family per term and global over 40 tests, per model × covariate set (as 4.06) ----------
fdr_part <- res %>% filter(term != "TGG_minus_AAT") %>%
  group_by(model, covariate_model, endpoint_family, term) %>%
  mutate(fdr_within_family_p_value = p.adjust(p_value, "BH"),
         hc3_fdr_within_family_p_value = p.adjust(hc3_p_value, "BH"),
         within_family_tests = n()) %>%
  group_by(model, covariate_model) %>%
  mutate(fdr_global_p_value = p.adjust(p_value, "BH"),
         hc3_fdr_global_p_value = p.adjust(hc3_p_value, "BH"), global_tests = n()) %>%
  ungroup()
contrast_part <- res %>% filter(term == "TGG_minus_AAT")   # outside the FDR families: FDR columns empty
res <- bind_rows(fdr_part, contrast_part)

fam_order <- unique(outcome_map$endpoint_family)
res <- res %>%
  mutate(model = factor(model, c("joint", "marginal")),
         covariate_model = factor(covariate_model, names(covariate_sets)),
         term = factor(term, c("rs3842753_dosage", "rs3842752_dosage", "TGG_minus_AAT")),
         endpoint_family = factor(endpoint_family, fam_order),
         endpoint_label = factor(endpoint_label, outcome_map$endpoint_label)) %>%
  arrange(covariate_model, model, term, endpoint_family, endpoint_label) %>%
  mutate(across(c(model, covariate_model, term, endpoint_family, endpoint_label), as.character)) %>%
  select(covariate_model, model, model_formula_terms, term, haplotype_term, comparison,
         endpoint_family, endpoint_label, outcome_raw, outcome,
         beta, std_error, conf_low, conf_high, p_value,
         hc3_std_error, hc3_conf_low, hc3_conf_high, hc3_p_value,
         n, residual_df, r_squared, adj_r_squared, term_vif,
         within_family_tests, fdr_within_family_p_value, hc3_fdr_within_family_p_value,
         global_tests, fdr_global_p_value, hc3_fdr_global_p_value)

write_csv(res, file.path(result_dir, "Fig3_marginal_joint_haplotype_results_20261210.csv"), na = "")
write_csv(dia, file.path(result_dir, "Fig3_marginal_joint_haplotype_diagnostics_20261210.csv"), na = "")
