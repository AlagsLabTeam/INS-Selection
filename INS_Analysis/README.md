# INS Methods codebase (modelling and analysis scripts), 2026-12-10

These are the modelling and analysis scripts behind the Methods sections written by PN in `Methods_20261209_revised.docx`. Each file is the full script that produced the reported results. Each script's header was rewritten to three parts: Description (model as a formula), Inputs and Outputs (result tables only). Console messages, printed tables, session-information files, run logs and internal checks (assertions, overwrite guards, check tables and comparisons with earlier results) were removed from the code; the analysis code is unchanged. The remaining `tryCatch` calls are part of the analysis: they record failed model fits as notes, skip failed bootstrap resamples, or record VIF diagnostics. Script names are `NN_<analysis>` (run order within the folder; no date), and the figure each script feeds is listed in `SCRIPT_MAP.md`; `SCRIPT_MAP.md` matches each codebase script to its original script and location. `MANIFEST.tsv` lists each source path with the SHA-256 of the source and of the codebase copy.

Not included:
- **Data-preparation and pipeline scripts:** read deduplication and genotyping, module scoring, GWAS harmonisation, LD-panel construction, WASP remapping, UMI counting, ASE class assignment, donor selection.
- **Plotting scripts.**
- **Analyses run by other people:** All of Us haplotypes, VNTR, 1000 Genomes, UK Biobank, ancient DNA, CLUES2, AGES.

| Methods section | Folder | Scripts |
|---|---|---|
| GWAS summary statistics and COJO | `01_gwas_cojo/` | GCTA-COJO conditional and joint analyses |
| Islet function | `02_islet_function/` | Single-SNP models (primary, ancestry-adjusted, fully adjusted; HC3); joint haplotype model |
| Allele-specific expression (ASE) | `03_allele_specific_expression/` | Beta-binomial class models with permutation and bootstrap; sensitivity analyses, including untreated libraries |
| β-cell programmes | `04_beta_cell_programmes/` | Donor-level module models (89 donors, primary; 117 donors); antioxidant leave-one-gene-out |
| Gene-set analyses | `05_gene_set_analyses/` | DESeq2 (89 donors); Hallmark GSEA; competitive tests; random-gene-set test |
| Immune-visibility correlations | `06_immune_visibility_correlations/` | Partial Spearman correlations (Fig. 4d) |

Each folder is named after its Methods section and numbered in Methods order. The archive `../superseded_codebase/` uses the same folder names for the sections it holds (`00_genotyping_inputs` to `05_gene_set_analyses`; `00_genotyping_inputs` holds the data-preparation inputs).

## Environments
- R: `envs/iset-r`, exported in `00_environment/iset-r_export.yml`. It includes DESeq2 1.46.0, clusterProfiler 4.14.0, fgsea 1.32.2, msigdbr 26.1.1, glmmTMB 1.1.14, sandwich 3.1 and lmtest 0.9.
- COJO: run in the All of Us Researcher Workbench with gcta64.

## Inputs
The scripts read intermediate files (donor-level tables, count tables, DESeq2 inputs, `.ma` files and the LD reference). These were produced by the preparation scripts, which are not included. The Fig. 4d script (`06_immune_visibility_correlations/01_immune_partial_spearman_117donors.R`) uses only the size factors and gene filter of the 117-donor DESeq2 fit (`DESeq2_dds_117donors_ancestry_20261206.rds`), made by a script that is in the archive (`../superseded_codebase/05_gene_set_analyses/02_deseq2_tgg_aat_dosage_117donors.R`) because its differential-expression results are not reported. Paths are the absolute cluster paths as run (`/nfs/roberts/pi/pi_da749/pn269/Islet_Project/...`); they were not edited. Raw data and controlled-access data are not included.
