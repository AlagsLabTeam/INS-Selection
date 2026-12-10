# Description
#   Islet function, single-SNP models adjusted for donor ancestry (sensitivity); OLS per phenotype and SNP:
#     standardized functional phenotype ~ INS genotype dosage + age + sex + BMI + HbA1c + race
#   dosage = rs3842753-G or rs3842752-A copies (separate models). HC3 standard errors as a
#   robustness check; BH FDR within each endpoint family and across all tests.
#
# Inputs
#   results/stanford_functional_donor_level_dataset_20261117.csv
#
# Outputs
#   results/race_adjusted_functional_genotype_results_20261117.csv
#   results/{insulin_secretion,hormone_content,endocrine_composition,glucagon_secretion}_race_adjusted_results_20261117.csv
#   results/race_adjusted_functional_genotype_diagnostics_20261117.csv

set.seed(20261109)   # makes random steps reproducible

suppressPackageStartupMessages({
  library(broom)
  library(car)
  library(dplyr)
  library(lmtest)
  library(purrr)
  library(readr)
  library(sandwich)
  library(tibble)
  library(tidyr)
})

get_script_path <- function() {
  file_arg <- grep(
    "^--file=",
    commandArgs(trailingOnly = FALSE),
    value = TRUE
  )
  if (length(file_arg) > 0) {
    return(normalizePath(sub("^--file=", "", file_arg[[1]]), mustWork = TRUE))
  }
  normalizePath(
    file.path(
      getwd(),
      "Iset_analysis_4.06_20261117",
      "scripts",
      "04_race_adjusted_functional_genotype_associations_20261117.R"
    ),
    mustWork = TRUE
  )
}

safe_z <- function(x) {
  x_sd <- sd(x, na.rm = TRUE)
  if (is.na(x_sd) || x_sd == 0) {
    return(rep(NA_real_, length(x)))
  }
  as.numeric((x - mean(x, na.rm = TRUE)) / x_sd)
}

script_file <- get_script_path()
project_dir <- normalizePath(file.path(dirname(script_file), ".."), mustWork = TRUE)
result_dir <- file.path(project_dir, "results")
input_file <- file.path(
  result_dir,
  "stanford_functional_donor_level_dataset_20261117.csv"
)

functional_data <- read_csv(input_file, show_col_types = FALSE)

outcome_map <- tribble(
  ~endpoint_family, ~endpoint_label, ~outcome_raw,
  "insulin_secretion", "basal_insulin_secretion",
  "ins_basal_ng_ieq",
  "insulin_secretion", "first_phase_gsis",
  "ins_1st_auc_ng_ieq",
  "insulin_secretion", "second_phase_gsis",
  "ins_2nd_auc_ng_ieq",
  "insulin_secretion", "total_gsis",
  "ins_g_16_7_auc_ng_ieq",
  "insulin_secretion", "glucose_stimulation_index",
  "ins_g_16_7_si",
  "insulin_secretion", "ibmx_potentiated_insulin_secretion",
  "ins_g_16_7_ibmx_100_auc_ng_ieq",
  "insulin_secretion", "ibmx_stimulation_index",
  "ins_g_16_7_ibmx_100_si",
  "insulin_secretion", "kcl_stimulated_insulin_secretion",
  "ins_kcl_20_auc_ng_ieq",
  "insulin_secretion", "kcl_stimulation_index",
  "ins_kcl_20_si",
  "hormone_content", "insulin_content",
  "islet_insulin_content_ng_ieq",
  "hormone_content", "glucagon_content",
  "islet_glucagon_content_pg_ieq",
  "endocrine_composition", "beta_cell_percentage",
  "beta_cells",
  "endocrine_composition", "alpha_cell_percentage",
  "alpha_cells",
  "endocrine_composition", "delta_cell_percentage",
  "delta_cells",
  "glucagon_secretion", "basal_glucagon_secretion",
  "gcg_basal_pg_ieq",
  "glucagon_secretion", "glucose_suppressed_glucagon_secretion",
  "gcg_g_16_7_auc_pg_ieq",
  "glucagon_secretion", "glucagon_inhibition_index",
  "gcg_g_16_7_ii",
  "glucagon_secretion", "ibmx_potentiated_glucagon_secretion",
  "gcg_g_16_7_ibmx_100_auc_pg_ieq",
  "glucagon_secretion", "low_glucose_adrenaline_stimulated_glucagon_secretion",
  "gcg_g_1_7_epi_1_auc_pg_ieq",
  "glucagon_secretion", "kcl_stimulated_glucagon_secretion",
  "gcg_kcl_20_auc_pg_ieq"
) %>%
  mutate(outcome = paste0(outcome_raw, "_race_adjusted_z"))

predictors <- c("rs3842752_dosage", "rs3842753_dosage")
continuous_covariates <- c("age", "bmi", "hba1c")
categorical_covariates <- c("sex", "race")
covariates <- c("age", "sex", "bmi", "hba1c", "race")

model_data <- functional_data %>%
  mutate(
    across(all_of(continuous_covariates), safe_z),
    across(all_of(categorical_covariates), factor)
  )

for (i in seq_len(nrow(outcome_map))) {
  model_data[[outcome_map$outcome[[i]]]] <-
    safe_z(model_data[[outcome_map$outcome_raw[[i]]]])
}

adjusted_vif <- function(fit) {
  vif_result <- tryCatch(
    suppressWarnings(car::vif(fit)),
    error = function(e) NA_real_
  )
  if (length(vif_result) == 1 && is.na(vif_result)) {
    return(NA_real_)
  }
  if (is.matrix(vif_result)) {
    return(max(vif_result[, "GVIF^(1/(2*Df))"], na.rm = TRUE))
  }
  max(vif_result, na.rm = TRUE)
}

fit_one_model <- function(endpoint_family,
                          endpoint_label,
                          outcome_raw,
                          outcome,
                          predictor) {
  analysis_data <- model_data %>%
    select(all_of(c(outcome, predictor, covariates))) %>%
    drop_na() %>%
    droplevels()

  model_formula <- reformulate(
    c(predictor, covariates),
    response = outcome
  )
  fit <- lm(model_formula, data = analysis_data)

  coefficient <- tidy(fit, conf.int = TRUE) %>%
    filter(term == predictor)
  model_summary <- glance(fit)

  robust_test <- lmtest::coeftest(
    fit,
    vcov. = sandwich::vcovHC(fit, type = "HC3")
  )
  robust_row <- robust_test[predictor, ]
  robust_critical <- qt(0.975, df = df.residual(fit))

  bp <- lmtest::bptest(fit)
  shapiro <- shapiro.test(residuals(fit))
  cooks <- cooks.distance(fit)

  result <- tibble(
    endpoint_family = endpoint_family,
    endpoint_label = endpoint_label,
    model_set = "stanford_non_diabetic_functional_donors",
    covariate_model = "primary_plus_race",
    outcome_raw = outcome_raw,
    outcome = outcome,
    predictor = predictor,
    beta = coefficient$estimate,
    std_error = coefficient$std.error,
    conf_low = coefficient$conf.low,
    conf_high = coefficient$conf.high,
    p_value = coefficient$p.value,
    hc3_std_error = unname(robust_row[["Std. Error"]]),
    hc3_conf_low = coefficient$estimate -
      robust_critical * unname(robust_row[["Std. Error"]]),
    hc3_conf_high = coefficient$estimate +
      robust_critical * unname(robust_row[["Std. Error"]]),
    hc3_p_value = unname(robust_row[["Pr(>|t|)"]]),
    n = nrow(analysis_data),
    residual_df = df.residual(fit),
    r_squared = model_summary$r.squared,
    adj_r_squared = model_summary$adj.r.squared
  )

  diagnostics <- tibble(
    endpoint_family = endpoint_family,
    endpoint_label = endpoint_label,
    predictor = predictor,
    n = nrow(analysis_data),
    model_rank = fit$rank,
    model_columns = ncol(model.matrix(fit)),
    rank_deficient = fit$rank < ncol(model.matrix(fit)),
    max_adjusted_vif = adjusted_vif(fit),
    condition_number = kappa(model.matrix(fit), exact = TRUE),
    shapiro_w = unname(shapiro$statistic),
    shapiro_p_value = shapiro$p.value,
    breusch_pagan_statistic = unname(bp$statistic),
    breusch_pagan_df = unname(bp$parameter),
    breusch_pagan_p_value = bp$p.value,
    max_cooks_distance = max(cooks, na.rm = TRUE),
    influential_n_4_over_n = sum(cooks > (4 / nrow(analysis_data)))
  )

  list(result = result, diagnostics = diagnostics)
}

model_grid <- crossing(
  outcome_map,
  predictor = predictors
)

fits <- pmap(model_grid, fit_one_model)

association_results <- bind_rows(map(fits, "result")) %>%
  group_by(endpoint_family, predictor) %>%
  mutate(
    fdr_within_family_p_value = p.adjust(p_value, method = "BH"),
    hc3_fdr_within_family_p_value = p.adjust(hc3_p_value, method = "BH")
  ) %>%
  ungroup() %>%
  mutate(
    fdr_global_p_value = p.adjust(p_value, method = "BH"),
    hc3_fdr_global_p_value = p.adjust(hc3_p_value, method = "BH")
  ) %>%
  arrange(endpoint_family, endpoint_label, predictor)

diagnostics <- bind_rows(map(fits, "diagnostics")) %>%
  arrange(endpoint_family, endpoint_label, predictor)

write_csv(
  association_results,
  file.path(result_dir, "race_adjusted_functional_genotype_results_20261117.csv"),
  na = ""
)

write_csv(
  filter(association_results, endpoint_family == "insulin_secretion"),
  file.path(result_dir, "insulin_secretion_race_adjusted_results_20261117.csv"),
  na = ""
)

write_csv(
  filter(association_results, endpoint_family == "hormone_content"),
  file.path(result_dir, "hormone_content_race_adjusted_results_20261117.csv"),
  na = ""
)

write_csv(
  filter(association_results, endpoint_family == "endocrine_composition"),
  file.path(result_dir, "endocrine_composition_race_adjusted_results_20261117.csv"),
  na = ""
)

write_csv(
  filter(association_results, endpoint_family == "glucagon_secretion"),
  file.path(result_dir, "glucagon_secretion_race_adjusted_results_20261117.csv"),
  na = ""
)

write_csv(
  diagnostics,
  file.path(result_dir, "race_adjusted_functional_genotype_diagnostics_20261117.csv"),
  na = ""
)
