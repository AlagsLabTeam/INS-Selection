# INS Selection

| Methods section | Folder | Scripts |
|---|---|---|
| GWAS summary statistics and COJO | `01_gwas_cojo/` | GCTA-COJO conditional and joint analyses |
| Islet function | `02_islet_function/` | Single-SNP models (primary, ancestry-adjusted, fully adjusted; HC3); joint haplotype model |
| Allele-specific expression (ASE) | `03_allele_specific_expression/` | Beta-binomial class models with permutation and bootstrap; sensitivity analyses, including untreated libraries |
| β-cell programmes | `04_beta_cell_programmes/` | Donor-level module models (89 donors, primary; 117 donors); antioxidant leave-one-gene-out |
| Gene-set analyses | `05_gene_set_analyses/` | DESeq2 (89 donors); Hallmark GSEA; competitive tests; random-gene-set test |
| Immune-visibility correlations | `06_immune_visibility_correlations/` | Partial Spearman correlations (Fig. 4d) |

## Environments
- R: `envs/iset-r`, exported in `00_environment/iset-r_export.yml`. It includes DESeq2 1.46.0, clusterProfiler 4.14.0, fgsea 1.32.2, msigdbr 26.1.1, glmmTMB 1.1.14, sandwich 3.1 and lmtest 0.9.
- COJO: run in the All of Us Researcher Workbench with gcta64.
