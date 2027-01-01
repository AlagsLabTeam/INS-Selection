# Description
#   Islet function, single-SNP and joint haplotype models adjusted for genetic ancestry (PC1 to PC5 or inferred
#   ancestry group, replacing reported race), 265 donors without diabetes; OLS per phenotype and genotype:
#     A1  z(phenotype) ~ dosage + age + sex + BMI + HbA1c + PC1..PC5
#     A2  z(phenotype) ~ dosage + age + sex + BMI + HbA1c + inferred ancestry group (EUR reference; AFR, AMR, EAS)
#     A3  z(phenotype) ~ dosage + age + sex + BMI + HbA1c + PC1..PC5 + centre + culture time + transit time
#     A4  A1 in genetically inferred European donors only
#     A5  z(phenotype) ~ TGG copies + AAT copies + age + sex + BMI + HbA1c + PC1..PC5 (AGT reference; TGG vs AAT contrast)
#     A6  A1 + alpha-cell fraction (hormone content phenotypes)
#   Comparators in the same donors: primary (age, sex, BMI, HbA1c), + reported race, + race and processing,
#   joint primary, reported White donors, beta- or alpha-cell composition, primary in inferred European donors.
#   dosage = rs3842753-G or rs3842752-A copies (separate models). Phenotype and continuous covariates z-scored over
#   the analysed donors before complete-case exclusion; PCs z-scored once over the 265 donors. HC3 standard errors
#   as a robustness check; BH FDR within each model, endpoint family and term, and across the 20 or 40 tests.
#
# Inputs
#   Source Data New Fig.3.xlsx (sheets N=299_Race_ethnicity, N=268_Genetic Ancestry)
#   INS_variants_IIDP_268samples.xlsx
#
# Outputs
#   results/model_input_265donors_20261228.csv
#   results/all_model_results_20261228.csv
#   results/model_diagnostics_20261228.csv
#   results/variance_inflation_20261228.csv

suppressPackageStartupMessages({library(readxl); library(dplyr); library(purrr); library(tidyr); library(tibble); library(readr)
  library(car); library(sandwich); library(lmtest)})
sf <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])); proj <- dirname(dirname(sf)); trail <- dirname(proj)
out <- function(x, f) write_csv(x, file.path(proj, "results", f), na = "")
safe_z <- function(x) { s <- sd(x, na.rm = TRUE); if (is.na(s) || s == 0) return(rep(NA_real_, length(x))); as.numeric((x - mean(x, na.rm = TRUE)) / s) }
num <- function(x) suppressWarnings(as.numeric(ifelse(trimws(x) %in% c("-", ""), NA, x)))

om <- tribble(~family, ~label, ~header, ~id,
 "Insulin secretion","Basal insulin secretion","INS-basal (ng/IEQ)","ins_basal_ng_ieq",
 "Insulin secretion","First-phase GSIS","INS-1st AUC (ng/IEQ)","ins_1st_auc_ng_ieq",
 "Insulin secretion","Second-phase GSIS","INS-2nd AUC (ng/IEQ)","ins_2nd_auc_ng_ieq",
 "Insulin secretion","Total GSIS","INS-G 16.7-AUC (ng/IEQ)","ins_g_16_7_auc_ng_ieq",
 "Insulin secretion","Glucose stimulation index","INS-G 16.7-SI","ins_g_16_7_si",
 "Insulin secretion","IBMX-potentiated insulin secretion","INS-G 16.7 + IBMX 100-AUC (ng/IEQ)","ins_g_16_7_ibmx_100_auc_ng_ieq",
 "Insulin secretion","IBMX stimulation index","INS-G 16.7 + IBMX 100-SI","ins_g_16_7_ibmx_100_si",
 "Insulin secretion","KCl-stimulated insulin secretion","INS-KCl 20-AUC (ng/IEQ)","ins_kcl_20_auc_ng_ieq",
 "Insulin secretion","KCl stimulation index","INS-KCl 20-SI","ins_kcl_20_si",
 "Hormone content","Insulin content","Islet Insulin Content (ng/IEQ)","islet_insulin_content_ng_ieq",
 "Hormone content","Glucagon content","Islet Glucagon Content (pg/IEQ)","islet_glucagon_content_pg_ieq",
 "Endocrine composition","Beta cells (%)","Beta Cells (%)","beta_cells",
 "Endocrine composition","Alpha cells (%)","Alpha Cells (%)","alpha_cells",
 "Endocrine composition","Delta cells (%)","Delta Cells (%)","delta_cells",
 "Glucagon secretion","Basal glucagon secretion","GCG-basal (pg/IEQ)","gcg_basal_pg_ieq",
 "Glucagon secretion","Glucose-suppressed glucagon secretion","GCG-G 16.7-AUC (pg/IEQ)","gcg_g_16_7_auc_pg_ieq",
 "Glucagon secretion","Glucagon inhibition index","GCG-G 16.7-II","gcg_g_16_7_ii",
 "Glucagon secretion","IBMX-potentiated glucagon secretion","GCG-G 16.7 + IBMX 100-AUC (pg/IEQ)","gcg_g_16_7_ibmx_100_auc_pg_ieq",
 "Glucagon secretion","Low glucose + adrenaline glucagon secretion","GCG-G 1.7 + Epi 1-AUC (pg/IEQ)","gcg_g_1_7_epi_1_auc_pg_ieq",
 "Glucagon secretion","KCl-stimulated glucagon secretion","GCG-KCl 20-AUC (pg/IEQ)","gcg_kcl_20_auc_pg_ieq")
PC <- paste0("PC", 1:5); G <- "rs3842753"; A <- "rs3842752"

# ---- build the 265-donor data from the two workbooks ----------------------------------------------------------
sdf <- file.path(proj, "Source Data New Fig.3.xlsx")
ph <- suppressMessages(read_excel(sdf, "N=299_Race_ethnicity", skip = 1, col_types = "text")) %>% filter(grepl("SAMN", RRID)) %>% mutate(samn = sub("^RRID:", "", trimws(RRID)))
an <- suppressMessages(read_excel(sdf, "N=268_Genetic Ancestry", skip = 1, col_types = "text")) %>% filter(grepl("SAMN", DONOR_RRID)) %>% mutate(samn = trimws(DONOR_RRID))
gt <- suppressMessages(read_excel(file.path(proj, "INS_variants_IIDP_268samples.xlsx"), col_types = "text"))
g <- as.data.frame(t(gt[, -(1:5)])); names(g) <- gt$ID; g <- g %>% rownames_to_column("donor") %>% mutate(across(-donor, as.integer), samn = ifelse(grepl("SAMN", donor), sub(".*_(SAMN\\d+)$", "\\1", donor), NA))
g <- filter(g, !is.na(samn))
p2 <- ph[match(g$samn, ph$samn), ]; a2 <- an[match(g$samn, an$samn), ]
d <- tibble(donor = g$donor, samn = g$samn, rs3842753 = g$rs3842753, rs3842752 = g$rs3842752, rs689 = g$rs689, disease = trimws(p2$Disease),
  age = num(p2$`Age (years)`), sex = trimws(p2$Sex), bmi = num(p2$BMI), hba1c = num(p2$`Donor HbA1c`), race = trimws(p2$Race), center = trimws(p2$Center),
  culture = num(p2$`Pre-shipment Culture Time (hours)`), transit = num(p2$`Islet Transit Time (hours)`),
  superpop = factor(a2$SuperPopulationClass, c("EUR", "AFR", "AMR", "EAS")), population = a2$PopulationClass)
for (p in PC) { d[[paste0(p, "_raw")]] <- as.numeric(a2[[p]]); d[[p]] <- safe_z(d[[paste0(p, "_raw")]]) }
for (i in seq_len(nrow(om))) d[[om$id[i]]] <- num(p2[[om$header[i]]])
out(d, "model_input_265donors_20261228.csv")

# ---- fitting ------------------------------------------------------------------------------------------------------
base <- c("age", "sex", "bmi", "hba1c"); proc <- c("center", "culture", "transit")
CONT <- c("age", "bmi", "hba1c", "culture", "transit", "alpha_cells", "beta_cells")
vif_tab <- function(f) { v <- car::vif(f); if (is.matrix(v)) tibble(term = rownames(v), vif = v[, "GVIF"], df = v[, "Df"], adj = v[, 3]) else tibble(term = names(v), vif = v, df = 1, adj = sqrt(v)) }
fit <- function(data, model, id, pred, covs) {
  m <- data.frame(y = safe_z(data[[id]]), data[c(pred, covs)])
  for (v in intersect(covs, CONT)) m[[v]] <- safe_z(m[[v]])
  for (v in intersect(covs, c("sex", "race", "center"))) m[[v]] <- factor(m[[v]])
  m <- droplevels(drop_na(m)); f <- lm(reformulate(c(pred, covs), "y"), m); V <- vcov(f); H <- vcovHC(f, type = "HC3"); r <- df.residual(f); tc <- qt(.975, r)
  L <- setNames(lapply(pred, function(p) setNames(1, p)), pred); if (length(pred) == 2) L$TGG_vs_AAT <- setNames(c(1, -1), pred)
  o <- om[om$id == id, ]
  res <- imap_dfr(L, function(l, nm) { w <- names(l); b <- sum(l * coef(f)[w]); s <- sqrt(drop(t(l) %*% V[w, w] %*% l)); h <- sqrt(drop(t(l) %*% H[w, w] %*% l))
    tibble(model, family = o$family, phenotype = o$label, id, term = nm, beta = b, se = s, lo = b - tc * s, hi = b + tc * s, t = b / s, p = 2 * pt(-abs(b / s), r),
           hc3_se = h, hc3_lo = b - tc * h, hc3_hi = b + tc * h, hc3_p = 2 * pt(-abs(b / h), r), n = nrow(m), df = r) })
  sh <- shapiro.test(residuals(f)); bp <- bptest(f)
  dia <- tibble(model, predictors = paste(pred, collapse = " + "), covariates = paste(covs, collapse = ", "), phenotype = o$label, n = nrow(m), rank = f$rank, columns = length(coef(f)), non_estimable = sum(is.na(coef(f))),
    condition_number = kappa(model.matrix(f), exact = TRUE), shapiro_p = sh$p.value, bp_p = unname(bp$p.value), max_cook = max(cooks.distance(f)), max_leverage = max(hatvalues(f)))
  list(res = res, dia = dia, vif = mutate(vif_tab(f), model, predictors = paste(pred, collapse = " + "), phenotype = o$label, n = nrow(m), .before = 1))
}
run <- function(data, model, preds, covs, ids = om$id) { z <- list_flatten(map(preds, function(p) map(ids, ~ fit(data, model, .x, p, covs)))); list(res = map_dfr(z, "res"), dia = map_dfr(z, "dia"), vif = map_dfr(z, "vif")) }
bh <- function(r, wide = TRUE) { r <- r %>% group_by(model, family, term) %>% mutate(fdr_family = p.adjust(p, "BH"), hc3_fdr_family = p.adjust(hc3_p, "BH"), m = n()) %>% ungroup()
  if (wide) r <- r %>% group_by(model, term) %>% mutate(fdr_all20 = p.adjust(p, "BH")) %>% group_by(model) %>% mutate(fdr_all40 = p.adjust(p, "BH")) %>% ungroup(); r }
sv <- list(A, G); jt <- list(c(G, A)); eur <- function(x) filter(x, superpop == "EUR"); wht <- function(x) filter(x, race == "White")
comp <- function(data, model, extra, ids) { z <- map(ids, function(i) { fam <- om$family[om$id == i]; cf <- if (fam == "Insulin secretion" || i == "islet_insulin_content_ng_ieq") "beta_cells" else "alpha_cells"; fit(data, model, i, G, c(base, extra, cf)) })
  list(res = map_dfr(z, "res"), dia = map_dfr(z, "dia"), vif = map_dfr(z, "vif")) }

# ---- model sets ---------------------------------------------------------------------------------------------------------
nocomp <- om$id[om$family != "Endocrine composition"]; horm <- om$id[om$family == "Hormone content"]
comparators <- function(x) list(primary = run(x, "primary", sv, base), race = run(x, "race", sv, c(base, "race")), fully = run(x, "fully", sv, c(base, "race", proc)),
  joint_primary = run(x, "joint_primary", jt, base), white = run(wht(x), "white", sv, base), composition_primary = comp(x, "composition_primary", NULL, nocomp))
N <- comparators(d)
fdr <- function(l) imap_dfr(l, ~ bh(.x$res, wide = !(.y %in% c("joint_primary", "A5", "composition_primary", "A6"))))

# ---- ancestry models A1 to A6 -----
N$A1 <- run(d, "A1", sv, c(base, PC)); N$A2 <- run(d, "A2", sv, c(base, "superpop")); N$A3 <- run(d, "A3", sv, c(base, PC, proc))
N$A4 <- run(eur(d), "A4", sv, c(base, PC)); N$primary_EUR <- run(eur(d), "primary_EUR", sv, base)
N$A5 <- run(d, "A5", jt, c(base, PC)); N$A6 <- comp(d, "A6", PC, horm)
R <- fdr(N); D <- map_dfr(N, "dia"); V <- map_dfr(N, "vif")
out(R, "all_model_results_20261228.csv"); out(D, "model_diagnostics_20261228.csv"); out(V, "variance_inflation_20261228.csv")
