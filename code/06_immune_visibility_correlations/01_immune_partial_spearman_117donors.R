#!/usr/bin/env Rscript
# Description
#   Partial Spearman correlations (Fig. 4d), 117 donors, between 39 immune-visibility features and
#   30 ER-stress, proteostasis and mTORC1 features (genes: DESeq2-normalised counts; modules: donor
#   scores). Feature ranks are residualised on the covariates and correlated:
#     rank(feature) ~ sex + rank(age) + rank(BMI) + diabetes + ancestry + rank(log_beta);  ρ = cor(residuals)
#   BH FDR over the 1,142 distinct pairs. Also: interaction with rs3842753-G dosage (G),
#     rank(row feature) ~ covariates + rank(column feature) * G   (BH over ordered pairs);
#   carriers and non-carriers separately; donors without T1D; each row feature against all genes.
#
# Inputs
#   ../Iset_analysis_4.11_competitive_antioxidant_20261206/results/DESeq2_dds_117donors_ancestry_20261206.rds
#   ../Iset_analysis_4.01_haplotype_dosage_module_donors_20261127/results/donor_sample_sheet_20261127.tsv
#   ../Iset_analysis_4.04_mTORC1_6gene_20261204/results/module_donor_level_donor_table_20261204.csv
#   ../Iset_analysis_4.04_mTORC1_6gene_20261204/results/Beta_Cell_Module_Gene_Sets_20261204.csv
#   ../Iset_analysis_4.04_20261117/results/Figure_Beta_Cell_Modules_Rank_Normalized_by_rs3842753_revised_source_data_20261117.csv   (module names)
#   ../Data_Preprocessing_20261117/scripts/00_get_meta_summary_data_20261117.R   (module gene lists, pathways_list)
#
# Outputs
#   results/{Fig4d_cells_primary,Fig4d_cells_genotype,Fig4d_cells_sensitivity,sensitivity_summary}_117donors_20261206.csv
#   results/{background_by_row_feature,feature_map,Fig4d_cells_display,layout,donor_table,gene_accounting}_117donors_20261206.csv
suppressPackageStartupMessages({ library(DESeq2); library(data.table) })
args_all <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args_all[grep("^--file=", args_all)][1])))
proj <- dirname(here); trail <- dirname(proj)
res_dir <- file.path(proj, "results")
TAG <- "_117donors_20261206"
out <- function(name, ext = ".csv") file.path(res_dir, paste0(name, TAG, ext))

# ----------------------------------------------------------------------------------- inputs ------------
inp <- c(
  dds   = "Iset_analysis_4.11_competitive_antioxidant_20261206/results/DESeq2_dds_117donors_ancestry_20261206.rds",
  sheet = "Iset_analysis_4.01_haplotype_dosage_module_donors_20261127/results/donor_sample_sheet_20261127.tsv",
  mods  = "Iset_analysis_4.04_mTORC1_6gene_20261204/results/module_donor_level_donor_table_20261204.csv",
  sets  = "Iset_analysis_4.04_mTORC1_6gene_20261204/results/Beta_Cell_Module_Gene_Sets_20261204.csv",
  names = "Iset_analysis_4.04_20261117/results/Figure_Beta_Cell_Modules_Rank_Normalized_by_rs3842753_revised_source_data_20261117.csv")
module_script <- file.path(trail, "Data_Preprocessing_20261117/scripts/00_get_meta_summary_data_20261117.R")

dds <- readRDS(file.path(trail, inp[["dds"]]))
cd <- as.data.frame(colData(dds)); donors <- colnames(dds); n_all <- length(donors)
nc <- counts(dds, normalized = TRUE); rc <- counts(dds)
sheet <- fread(file.path(trail, inp[["sheet"]])); mods <- fread(file.path(trail, inp[["mods"]]))
sets <- fread(file.path(trail, inp[["sets"]])); disp <- fread(file.path(trail, inp[["names"]]))

sheet <- sheet[match(donors, donor)]; mods <- mods[match(donors, donor)]
treated <- sheet$n_treated > 0

# ---- TASK-116: restrict to the 117 donors without a treated library ----------------------------------
keep <- which(!treated)
cd <- cd[keep, , drop = FALSE]; donors <- donors[keep]; n_all <- length(donors)
nc <- nc[, keep, drop = FALSE]; rc <- rc[, keep, drop = FALSE]; sheet <- sheet[keep]; mods <- mods[keep]; treated <- treated[keep]

# ----------------------------------------------------------------------------------- module gene lists --
src <- readLines(module_script)
i0 <- grep("^pathways_list <- list\\(", src); i1 <- i0 + which(src[(i0 + 1):length(src)] == ")")[1]
pl <- eval(parse(text = paste(src[i0:i1], collapse = "\n")))
pl$mTORC1_signaling[pl$mTORC1_signaling == "S6K1"] <- "RPS6KB1"   # TASK-099 definition: official symbol, same position
mapped <- lapply(setNames(names(pl), names(pl)), function(m) sets[module == m & mapped == TRUE, gene])
pl_sym <- pl                                                              # symbols already official

ROW_MODS <- c("Primary_Antigen_Presentation", "Immunoproteasome", "Interferon_Response", "Beta_Stress_Immune_Visibility")
COL_MODS <- c("PERK_ATF4", "IRE1a_XBP1", "ATF6_branch", "unfolded_protein_response", "proteostasis", "mTORC1_signaling")
in_dds <- function(v) v[v %in% rownames(dds)]
row_groups <- lapply(setNames(ROW_MODS, ROW_MODS), function(m) in_dds(pl_sym[[m]]))
col_groups <- lapply(setNames(COL_MODS, COL_MODS), function(m) in_dds(pl_sym[[m]]))
row_genes_u <- unique(unlist(row_groups, use.names = FALSE)); col_genes_u <- unique(unlist(col_groups, use.names = FALSE))
both_axes <- sort(intersect(row_genes_u, col_genes_u))
row_ids <- c(row_genes_u, paste0("module:", ROW_MODS)); col_ids <- c(col_genes_u, paste0("module:", COL_MODS))
all_genes <- unique(c(row_genes_u, col_genes_u))

# labels
ALIAS <- c(EIF2AK3 = "PERK", ERN1 = "IRE1\u03b1", HSPA5 = "BiP", DDIT3 = "CHOP", PPP1R15A = "GADD34")
nice_mod <- function(x) { x <- gsub("IRE1a", "IRE1\u03b1", x); x <- sub("^(PERK|IRE1\u03b1)-", "\\1\u2013", x); gsub("Beta-cell", "\u03b2-cell", x) }
mod_label <- setNames(nice_mod(disp$display_name), sub("_cell_avg$", "", disp$module))
gene_label <- function(g) ifelse(g %in% names(ALIAS), paste0(g, " (", ALIAS[g], ")"), g)

# display layout: one slot per (group, feature); genes repeated across groups
make_layout <- function(groups, mods_scores, axis) {
  d <- rbindlist(c(lapply(names(groups), function(m) data.table(group = mod_label[[m]], group_module = m, feature = groups[[m]])),
                   list(data.table(group = "Module scores", group_module = NA_character_, feature = paste0("module:", mods_scores)))))
  d[, `:=`(axis = axis, slot = paste0(fifelse(is.na(group_module), "scores", group_module), "|", feature), position = .I)]
  d[]
}
lay <- rbind(make_layout(row_groups, ROW_MODS, "row"), make_layout(col_groups, COL_MODS, "column"))

# feature table (one line per distinct feature and axis)
zero_frac <- rowMeans(rc == 0); mean_norm <- rowMeans(nc)
feat <- rbind(data.table(feature = row_ids, axis = "row"), data.table(feature = col_ids, axis = "column"))
feat[, type := fifelse(startsWith(feature, "module:"), "module score", "gene")]
feat[, module := fifelse(type == "gene", NA_character_, sub("^module:", "", feature))]
feat[, label := fifelse(type == "gene", gene_label(feature), mod_label[module])]
feat[, shown_in_groups := vapply(seq_len(.N), function(i) paste(lay[axis == feat$axis[i] & feature == feat$feature[i], group], collapse = "; "), "")]
feat[, member_of := vapply(seq_len(.N), function(i) {
  if (type[i] != "gene") return(NA_character_)
  paste(names(pl_sym)[vapply(pl_sym, function(v) feature[i] %in% v, TRUE)], collapse = ";") }, "")]
feat[type == "gene", `:=`(zero_fraction = zero_frac[feature], median_norm_count = apply(nc[feature, , drop = FALSE], 1, median), mean_norm_count = mean_norm[feature])]
feat[, low_detection := type == "gene" & !is.na(zero_fraction) & zero_fraction > 0.5]

# gene accounting: every mapped gene of the 10 modules
used_mods <- c(ROW_MODS, COL_MODS)
acc <- data.table(gene = unique(unlist(mapped[used_mods])))
acc[, modules := vapply(gene, function(g) paste(used_mods[vapply(pl_sym[used_mods], function(v) g %in% v, TRUE)], collapse = ";"), "")]
acc[, status := fcase(gene %in% row_genes_u & gene %in% col_genes_u, "shown as row and column",
                      gene %in% row_genes_u, "shown as row", gene %in% col_genes_u, "shown as column",
                      gene %in% c("IFITM1", "IFITM2", "OAS2", "CXCL10"), "not shown: removed by the 117-donor DESeq2 gene filter (>= 10 counts in >= 3 donors)",
                      default = "UNACCOUNTED")]

# ----------------------------------------------------------------------------------- data matrices ------
X <- cbind(t(nc[all_genes, ]), as.matrix(mods[, paste0(used_mods, "_cell_avg_mean"), with = FALSE]))
colnames(X) <- c(all_genes, paste0("module:", used_mods)); rownames(X) <- donors
cov_raw <- data.frame(sex = factor(cd$sex), age = cd$age, bmi = cd$bmi, log_beta = cd$log_beta,
                      diabetes = factor(cd$diabetes, levels = c("ND", "T2D", "T1D")),
                      ancestry = factor(cd$ancestry, levels = c("White", "Hispanic", "AfrAmBlack", "Asian")))
G <- cd$TGG

rank_cols <- function(M) apply(M, 2, rank, ties.method = "average")
resid_ranks <- function(C, M) { R <- rank_cols(M); Z <- qr.resid(qr(C), R); dimnames(Z) <- dimnames(R); Z }
design_for <- function(idx) {
  cv <- droplevels(cov_raw[idx, , drop = FALSE])
  for (v in c("age", "bmi", "log_beta")) cv[[v]] <- rank(cv[[v]], ties.method = "average")
  model.matrix(~ sex + age + bmi + log_beta + diabetes + ancestry, cv)
}
p_from_r <- function(r, df) 2 * pt(-abs(r) * sqrt(df / pmax(1 - r^2, .Machine$double.eps)), df)
fit_partial <- function(idx) {
  C <- design_for(idx); k <- qr(C)$rank - 1
  Rz <- resid_ranks(C, X[idx, , drop = FALSE])
  r <- cor(Rz[, row_ids, drop = FALSE], Rz[, col_ids, drop = FALSE]); df <- length(idx) - 2 - k
  list(r = r, p = p_from_r(r, df), df = df, n = length(idx), k = k, resid = Rz, C = C)
}
pairs <- CJ(row_feature = row_ids, col_feature = col_ids, sorted = FALSE)
pairs[, self_pair := row_feature == col_feature]
# genes on both axes give mirror pairs (A x B and B x A): the same correlation, tested once (unordered key)
pairs[, pair_key := fifelse(row_feature %in% both_axes & col_feature %in% both_axes,
                            mapply(function(a, b) paste(sort(c(a, b)), collapse = "|"), row_feature, col_feature),
                            paste(row_feature, col_feature, sep = "|"))]
pairs[, mirror_copy := !self_pair & duplicated(pair_key)]
tested <- !pairs$self_pair
canon <- tested & !pairs$mirror_copy
cells_long <- function(r, p) {
  d <- copy(pairs)
  ij <- cbind(match(d$row_feature, rownames(r)), match(d$col_feature, colnames(r)))
  d[, rho := r[ij]]; d[, p := p[ij]]
  d[self_pair == TRUE, `:=`(rho = NA_real_, p = NA_real_)]
  d
}
# correlations (symmetric): BH over the unordered distinct pairs, then copied to mirror cells
bh_sym <- function(p) {
  q <- rep(NA_real_, length(p)); qc <- p.adjust(p[canon], "BH")
  q[tested] <- qc[match(pairs$pair_key[tested], pairs$pair_key[canon])]; q
}
# interaction (not symmetric: the row feature is the outcome): BH over all ordered non-self pairs
bh_tested <- function(p) { q <- rep(NA_real_, length(p)); q[tested] <- p.adjust(p[tested], "BH"); q }

# ----------------------------------------------------------------------------------- primary ------------
idx_all <- seq_len(n_all)
prim <- fit_partial(idx_all)
cells <- cells_long(prim$r, prim$p)
cells[, `:=`(n_donors = prim$n, df = prim$df, fdr = bh_sym(p))]
cells[, signif := fcase(is.na(fdr), "", fdr < 0.001, "***", fdr < 0.01, "**", fdr < 0.05, "*", default = "")]

# shared-gene flags (module score vs a gene or score in it; self pairs excluded)
genes_of <- function(f) if (startsWith(f, "module:")) mapped[[sub("^module:", "", f)]] else f
cells[, shared_genes := fifelse(self_pair, "", mapply(function(a, b) paste(intersect(genes_of(a), genes_of(b)), collapse = ";"), row_feature, col_feature))]

# background: partial rho of each row feature with all DESeq2 genes (same covariates, same donors)
Rall <- resid_ranks(prim$C, t(nc))
bg <- cor(prim$resid[, row_ids, drop = FALSE], Rall)              # 39 x 15,554
decile <- setNames(cut(rank(mean_norm, ties.method = "first"), 10, labels = FALSE), rownames(nc))
cells[, c("bg_percentile", "bg_pool_size") := {
  out_p <- rep(NA_real_, .N); out_n <- rep(NA_integer_, .N)
  for (i in which(!self_pair)) {
    rf <- row_feature[i]; cf <- col_feature[i]
    pool <- if (startsWith(cf, "module:")) rownames(nc) else names(decile)[decile == decile[[cf]]]
    pool <- setdiff(pool, c(rf, cf))
    v <- bg[rf, pool]; out_p[i] <- 100 * mean(v <= rho[i]); out_n[i] <- length(pool)
  }
  list(out_p, out_n) }]
bg_row <- data.table(row_feature = row_ids, n_genes = ncol(bg),
                     bg_median_rho = apply(bg, 1, median), bg_q25 = apply(bg, 1, quantile, 0.25), bg_q75 = apply(bg, 1, quantile, 0.75),
                     bg_frac_abs_gt_0.3 = apply(abs(bg) > 0.3, 1, mean))

# ----------------------------------------------------------------------------------- rs3842753-G --------
Rk <- rank_cols(X)
geno <- copy(pairs)
geno[, c("int_beta", "int_se", "int_p") := {
  b <- se <- pv <- rep(NA_real_, .N)
  for (i in which(!self_pair)) {
    y <- Rk[, row_feature[i]]; x <- Rk[, col_feature[i]]
    D <- cbind(prim$C, x = x, G = G, xG = x * G)
    f <- lm.fit(D, y); dfr <- nrow(D) - f$rank
    s2 <- sum(f$residuals^2) / dfr; V <- s2 * chol2inv(qr.R(f$qr))
    j <- which(colnames(D) == "xG"); b[i] <- f$coefficients[[j]]; se[i] <- sqrt(V[j, j]); pv[i] <- 2 * pt(-abs(b[i] / se[i]), dfr)
  }
  list(b, se, pv) }]
geno[, int_df := n_all - (ncol(prim$C) + 3)]
geno[, int_fdr := bh_tested(int_p)]
for (grp in c("carriers", "noncarriers")) {
  idx <- if (grp == "carriers") which(G >= 1) else which(G == 0)
  r <- cor(prim$resid[idx, row_ids, drop = FALSE], prim$resid[idx, col_ids, drop = FALSE])
  d <- cells_long(r, p_from_r(r, length(idx) - 2))
  geno[, (paste0(grp, "_n")) := length(idx)]
  geno[, (paste0(grp, "_rho")) := d$rho]; geno[, (paste0(grp, "_p")) := d$p]; geno[, (paste0(grp, "_fdr")) := bh_sym(d$p)]
}

# ----------------------------------------------------------------------------------- sensitivities ------
sens_sets <- list(S2_no_T1D = which(cd$diabetes != "T1D"))
sens <- copy(pairs); sens_sum <- list()
for (s in names(sens_sets)) {
  f <- fit_partial(sens_sets[[s]]); d <- cells_long(f$r, f$p); fd <- bh_sym(d$p)
  sens[, (paste0(s, "_rho")) := d$rho]; sens[, (paste0(s, "_p")) := d$p]; sens[, (paste0(s, "_fdr")) := fd]
  t1 <- canon
  sens_sum[[s]] <- data.table(analysis = s, n_donors = f$n, covariate_df = f$k, residual_df = f$df, n_pairs = sum(t1),
                              spearman_of_rho_vs_primary = cor(cells$rho[t1], d$rho[t1], method = "spearman"),
                              sign_agreement = mean(sign(cells$rho[t1]) == sign(d$rho[t1])),
                              n_fdr05_primary = sum(cells$fdr[t1] < 0.05), n_fdr05_sensitivity = sum(fd[t1] < 0.05),
                              n_fdr05_both = sum(cells$fdr[t1] < 0.05 & fd[t1] < 0.05),
                              median_abs_rho_change = median(abs(d$rho[t1] - cells$rho[t1])), max_abs_rho_change = max(abs(d$rho[t1] - cells$rho[t1])))
}
sens_sum <- rbindlist(sens_sum)

# ----------------------------------------------------------------------------------- display table ------
lr <- lay[axis == "row", .(row_slot = slot, row_feature = feature, row_group = group, row_position = position)]
lc <- lay[axis == "column", .(col_slot = slot, col_feature = feature, col_group = group, col_position = position)]
dcell <- CJ(row_slot = lr$row_slot, col_slot = lc$col_slot, sorted = FALSE)
dcell <- merge(merge(dcell, lr, by = "row_slot"), lc, by = "col_slot")
dcell <- merge(dcell, cells, by = c("row_feature", "col_feature"))
setorder(dcell, row_position, col_position)

# ----------------------------------------------------------------------------------- write --------------
lab <- setNames(feat$label, feat$feature); typ <- setNames(feat$type, feat$feature)
lowd <- feat[, .(low = any(low_detection)), by = feature][, setNames(low, feature)]
add_meta <- function(d) d[, `:=`(row_label = lab[row_feature], row_type = typ[row_feature],
                                 col_label = lab[col_feature], col_type = typ[col_feature])][]
cells <- add_meta(cells); cells[, row_low_detection := lowd[row_feature]]; cells[, col_low_detection := lowd[col_feature]]
cells[, row_groups := feat[axis == "row"][match(cells$row_feature, feature), shown_in_groups]]
cells[, col_groups := feat[axis == "column"][match(cells$col_feature, feature), shown_in_groups]]
setcolorder(cells, c("row_feature", "row_label", "row_type", "row_groups", "col_feature", "col_label", "col_type", "col_groups", "self_pair",
                     "n_donors", "df", "rho", "p", "fdr", "signif", "shared_genes", "row_low_detection", "col_low_detection", "bg_percentile", "bg_pool_size"))
fwrite(cells, out("Fig4d_cells_primary"))
dcell <- add_meta(dcell); dcell[, row_low_detection := lowd[row_feature]]; dcell[, col_low_detection := lowd[col_feature]]
setcolorder(dcell, c("row_position", "row_slot", "row_group", "row_feature", "row_label", "row_type",
                     "col_position", "col_slot", "col_group", "col_feature", "col_label", "col_type", "self_pair",
                     "n_donors", "df", "rho", "p", "fdr", "signif", "shared_genes", "row_low_detection", "col_low_detection", "bg_percentile", "bg_pool_size"))
fwrite(dcell, out("Fig4d_cells_display"))
geno <- add_meta(geno); setcolorder(geno, c("row_feature", "row_label", "row_type", "col_feature", "col_label", "col_type", "self_pair"))
fwrite(geno, out("Fig4d_cells_genotype"))
fwrite(sens, out("Fig4d_cells_sensitivity")); fwrite(sens_sum, out("sensitivity_summary"))
bg_row[, `:=`(label = lab[row_feature])]; fwrite(bg_row, out("background_by_row_feature"))
fwrite(feat, out("feature_map")); fwrite(lay, out("layout")); fwrite(acc, out("gene_accounting"))
dt <- data.table(donor = donors, n_libraries = sheet$n_libraries, n_treated = sheet$n_treated, beta_cells = sheet$beta_cells,
                 sex = sheet$sex, age = sheet$age, bmi = sheet$bmi, diabetes = as.character(cd$diabetes), ancestry = as.character(cd$ancestry),
                 rs3842753_G_dosage = G, carrier = G >= 1, in_S1 = !treated, in_S2 = cd$diabetes != "T1D")
dt <- cbind(dt, as.data.table(X)); fwrite(dt, out("donor_table"))
