#!/usr/bin/env Rscript
# Description
#   Competitive tests of the antioxidant defence set (7 genes; 6 genes without SOD2) against all other
#   genes, on the TGG results of the two 89-donor DESeq2 fits:
#     Wilcoxon rank-sum test on the Wald statistic and on log2FC (7-gene set also with each gene left out);
#     fgsea preranked on the Wald statistic (nPermSimple 10,000).
#   Genome-wide shift of log2FC and Wald statistic, overall and by baseMean decile.
#
# Inputs
#   results/DESeq2_TGG_dosage_results_89donors{,_ancestry}_20261206.tsv
#
# Outputs
#   results/{competitive_set_tests,competitive_per_gene,competitive_leave_one_out}_89donors_20261206.csv
#   results/{global_shift_summary,global_shift_by_baseMean_decile}_89donors_20261206.csv
suppressPackageStartupMessages({library(data.table); library(fgsea)})
O <- function(x) file.path("results", paste0(x, "_89donors_20261206.csv"))
OUT <- O(c("competitive_set_tests", "competitive_per_gene", "competitive_leave_one_out", "global_shift_summary",
           "global_shift_by_baseMean_decile"))
AO7 <- c("NFE2L2", "HMOX1", "SOD1", "SOD2", "CAT", "GCLC", "TXNRD1"); AO6 <- setdiff(AO7, "SOD2")
SETS <- list(antioxidant_7genes = AO7, antioxidant_6genes_noSOD2 = AO6)
FITS <- c(`89_primary` = "results/DESeq2_TGG_dosage_results_89donors_20261206.tsv", `89_ancestry` = "results/DESeq2_TGG_dosage_results_89donors_ancestry_20261206.tsv")
st <- list(); pg <- list(); lo <- list(); gs <- list(); gd <- list()
for (fn in names(FITS)) { nm <- "TGG"
  d <- fread(FITS[[fn]])[!is.na(log2FoldChange) & !is.na(stat)]
  pl <- ecdf(d$log2FoldChange); ps <- ecdf(d$stat)
  ranks <- sort(setNames(d$stat, d$gene), decreasing = TRUE)
  set.seed(20261206)
  fg <- suppressWarnings(fgsea(SETS, ranks, minSize = 1, maxSize = 500, nPermSimple = 10000))
  for (sn in names(SETS)) {
    g <- SETS[[sn]]; s <- d[gene %in% g]; r <- d[!gene %in% g]; f <- fg[pathway == sn]
    st[[length(st) + 1]] <- data.table(fit = fn, coef = nm, set = sn, n_genes = nrow(s), n_background = nrow(r),
      set_mean_log2FC = mean(s$log2FoldChange), set_median_log2FC = median(s$log2FoldChange),
      genome_mean_log2FC = mean(d$log2FoldChange), genome_median_log2FC = median(d$log2FoldChange),
      centred_set_effect = mean(s$log2FoldChange) - median(d$log2FoldChange),
      set_mean_stat = mean(s$stat), genome_mean_stat = mean(d$stat),
      wilcoxon_P_stat = wilcox.test(s$stat, r$stat)$p.value, wilcoxon_P_log2FC = wilcox.test(s$log2FoldChange, r$log2FoldChange)$p.value,
      fgsea_NES = f$NES, fgsea_P = f$pval, fgsea_leading_edge = paste(unlist(f$leadingEdge), collapse = ";"))
  }
  s <- d[gene %in% AO7]
  pg[[length(pg) + 1]] <- data.table(fit = fn, coef = nm, gene = s$gene, baseMean = s$baseMean, log2FC = s$log2FoldChange, lfcSE = s$lfcSE,
                                     stat = s$stat, pvalue = s$pvalue, padj = s$padj,
                                     percentile_log2FC = 100 * pl(s$log2FoldChange), percentile_stat = 100 * ps(s$stat))
  for (x in AO7) { g <- setdiff(AO7, x)
    lo[[length(lo) + 1]] <- data.table(fit = fn, coef = nm, gene_left_out = x, set_mean_log2FC = mean(d[gene %in% g]$log2FoldChange),
                                       wilcoxon_P_stat = wilcox.test(d[gene %in% g]$stat, d[!gene %in% g]$stat)$p.value) }
  gs[[length(gs) + 1]] <- data.table(fit = fn, coef = nm, n_genes = nrow(d), mean_log2FC = mean(d$log2FoldChange), median_log2FC = median(d$log2FoldChange),
    trimmed_mean_log2FC_10pc = mean(d$log2FoldChange, trim = 0.1), share_log2FC_positive = mean(d$log2FoldChange > 0),
    mean_stat = mean(d$stat), median_stat = median(d$stat), share_stat_positive = mean(d$stat > 0),
    fdr05_up = sum(d$padj < 0.05 & d$log2FoldChange > 0, na.rm = TRUE), fdr05_down = sum(d$padj < 0.05 & d$log2FoldChange < 0, na.rm = TRUE),
    share_abs_log2FC_gt5 = mean(abs(d$log2FoldChange) > 5))
  d[, decile := cut(rank(baseMean, ties.method = "first"), breaks = quantile(seq_len(.N), 0:10 / 10), include.lowest = TRUE, labels = 1:10)]
  gd[[length(gd) + 1]] <- d[, .(fit = fn, coef = nm, baseMean_min = min(baseMean), baseMean_max = max(baseMean), median_log2FC = median(log2FoldChange),
                                mean_log2FC = mean(log2FoldChange), fdr05_up = sum(padj < 0.05 & log2FoldChange > 0, na.rm = TRUE)), by = decile][order(decile)]
}
st <- rbindlist(st); pg <- rbindlist(pg); lo <- rbindlist(lo); gs <- rbindlist(gs); gd <- rbindlist(gd)
fwrite(st, OUT[1]); fwrite(pg, OUT[2]); fwrite(lo, OUT[3]); fwrite(gs, OUT[4]); fwrite(gd, OUT[5])
