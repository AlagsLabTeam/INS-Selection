#!/usr/bin/env Rscript
# Description
#   Hallmark GSEA on genes ranked by the DESeq2 Wald statistic of TGG (89-donor fits, with and
#   without ancestry): clusterProfiler GSEA(by = "fgsea"), msigdbr collection H, minGSSize 10,
#   maxGSSize 500, eps 0; BH FDR over the 50 sets; rerun with nPermSimple = 10,000 if a set returns NA.
#
# Inputs
#   results/DESeq2_TGG_dosage_results_89donors{,_ancestry}_20261206.tsv
#
# Outputs
#   results/GSEA_ranked_list_TGG_Wald_89donors{,_ancestry}_20261206.csv
#   results/GSEA_Hallmark_TGG_Wald_all50_BH_89donors{,_ancestry}_20261206.csv
#   results/GSEA_Hallmark_TGG_Wald_gseaResult_89donors{,_ancestry}_20261206.rds
suppressPackageStartupMessages({library(data.table); library(clusterProfiler); library(msigdbr)})
S11 <- "results"
TAGS <- c("_ancestry", "")

h <- msigdbr(species = "Homo sapiens", collection = "H")
h_t2g <- unique(h[, c("gs_name", "gene_symbol")])
gsea_fun <- function(gene_list, lab) {            # TASK-046 run_gsea() + fallback, verbatim settings
  run_gsea <- function(...) {
    set.seed(20261124)
    GSEA(geneList = gene_list, TERM2GENE = h_t2g, minGSSize = 10, maxGSSize = 500, eps = 0,
         pvalueCutoff = 1, pAdjustMethod = "BH", by = "fgsea", seed = TRUE, verbose = FALSE, ...)
  }
  gsea <- run_gsea(); gres <- as.data.frame(gsea); fallback <- FALSE
  if (nrow(gres) < 50) {
    gsea <- run_gsea(nPermSimple = 10000); gres <- as.data.frame(gsea); fallback <- TRUE
  }
  gres$n_in_ranking <- gres$setSize; gres$n_in_hallmark <- as.integer(table(h_t2g$gs_name)[gres$ID])
  gres <- gres[order(gres$NES, decreasing = TRUE), ]
  list(gsea = gsea, gres = gres, fallback = fallback)
}

# ---- 89-donor fits ----------------------------------------------------------------------------------
for (tag in TAGS) {
  lab <- if (tag == "") "89 primary" else "89 + ancestry"
  t <- fread(sprintf(file.path(S11, "DESeq2_TGG_dosage_results_89donors%s_20261206.tsv"), tag))
  rank_df <- t[!is.na(stat), .(gene, stat)]
  gene_list <- sort(setNames(rank_df$stat, rank_df$gene), decreasing = TRUE)
  fwrite(data.frame(Gene = names(gene_list), RankMetric = unname(gene_list)), sprintf("results/GSEA_ranked_list_TGG_Wald_89donors%s_20261206.csv", tag))
  r <- gsea_fun(gene_list, lab); g <- r$gres
  fwrite(g, sprintf("results/GSEA_Hallmark_TGG_Wald_all50_BH_89donors%s_20261206.csv", tag))
  saveRDS(r$gsea, sprintf("results/GSEA_Hallmark_TGG_Wald_gseaResult_89donors%s_20261206.rds", tag))
}
