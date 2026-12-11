# Haplotype structure and frequency in All of Us

Code for the Methods section "Haplotype structure and frequency in All of Us". It builds the analysis set, reads rs689, rs3842752 and rs3842753 from the All of Us phased short-read release, and reports allele and haplotype frequencies, linkage disequilibrium, Hardy–Weinberg tests and F_ST by genetic ancestry.

| Methods section | Folder | Scripts |
|---|---|---|
| Haplotype structure and frequency in All of Us | `aou_haplotypes/` | Analysis set (sample QC, relatedness, ancestry), extraction and haplotype decoding from the phased release, allele and haplotype frequencies, LD (r², D′), Hardy–Weinberg, two-variant haplotypes, Hudson F_ST, figures |

## Scripts

Run in order, from any folder. Each script moves to the working folder itself (`/home/jupyter` by default, set `INS_WORKDIR` to change it). Run this folder before `aou_longread_vntr/`, which uses the haplotype file made by `02`.

| Script | What it does | Expected result in All of Us CDR v9 |
|---|---|---|
| `01_build_analysis_set.py` | From the two Cohort Builder exports (paths passed as `--cases` and `--controls`), keeps participants with short-read WGS, removes QC-flagged and relatedness-flagged participants, and keeps the six labelled ancestry groups | 724 cases and 357,209 controls |
| `02_extract_haplotypes.py` | Reads the three sites for the analysis set from the phased chr11 VCF, checks alleles and phasing, and writes each participant's two haplotypes | 3 records, 357,933 samples, all phased, none missing, 715,866 chromosomes |
| `03_frequencies.py` | Allele (Table A) and haplotype (Table B) frequencies by ancestry with 95% Wilson intervals, for all participants and controls only | rs689-T 0.2657 in AFR, TGG 0.2621 in AFR and 0.7184 in EUR |
| `04_ld_hwe_fst.py` | LD (Table C), Hardy–Weinberg (Table D), two-variant haplotypes (Table E), and Hudson F_ST against AFR for the TGG haplotype (Table F) and each variant (Table F2) | r² rs689–rs3842752 0.0394 in AFR, Hardy–Weinberg χ² 37.76 at rs689 in AMR, F_ST for TGG AFR vs EUR 0.3447 |
| `05_figures.py` | Haplotype frequencies by ancestry with the share of protective chromosomes carrying rs3842752-A, and LD heatmaps | Two figures |

`common.py` holds shared paths and helpers: the Wilson interval, the cell-hiding rule, Hudson F_ST and the conversion between haplotype orders.

## Definitions

- **Analysis set:** T1D cases (T1D diagnosis code, insulin, and no sustained oral antihyperglycaemic use) and controls (no type 1, type 2, gestational or unspecified diabetes), defined in the All of Us Cohort Builder, CDR C2025Q4R6. Participants without short-read WGS, flagged by All of Us sample QC (`aux/qc/flagged_samples.tsv`) or outside the maximal unrelated set (`aux/relatedness/relatedness_flagged_samples.tsv`, Hail `pc_relate`, kinship > 0.1) are removed. Ancestry is the All of Us `ancestry_pred` label (random forest on 16 principal components, HGDP and 1000 Genomes reference).
- **Genotypes and phase:** taken from the All of Us phased release (`aux/phasing/chr11.aou.v9.phased.filtered.vcf.bgz`, Beagle 5.5). No further phasing or imputation. All three sites are biallelic PASS sites with no missing genotypes.
- **Alleles** are GRCh38 forward strand. rs689 chr11:2,160,994 A>T, rs3842752 chr11:2,159,843 G>A, rs3842753 chr11:2,159,830 T>G. The risk allele is ALT at rs689 and rs3842753 but REF at rs3842752, so the code always names alleles and never counts ALT dosage.
- **Haplotype order.** Results use the manuscript order rs689, rs3842752, rs3842753: TGG (risk), AAT, AGT. The participant file `ins/ins_haplotypes_person.tsv.gz` keeps the order it was made in, rs689, rs3842753, rs3842752 (TGG, ATA, ATG), and `common.to_manuscript()` converts.
- **Frequencies** are the proportion of chromosomes within each ancestry group, with 95% Wilson intervals.
- **Hardy–Weinberg:** 1-df χ² test on genotype counts per variant and ancestry group. P < 0.05/18 (6 groups × 3 variants) is taken as deviation.
- **F_ST:** Hudson estimator, African-ancestry group against each other group. It is not compared with a genome-wide F_ST distribution.

## Data protection

The code runs only inside the All of Us Researcher Workbench with Controlled Tier access. Scripts write participant-level working files under `ins/`, which never leave the Workbench. Everything printed, and everything under `ins/results/haplotypes/`, follows the All of Us Data and Statistics Dissemination Policy:

- No count from 1 to 19 is shown. Within each table, extra cells are hidden (smallest first) until no hidden cell can be recovered by subtracting the shown cells from the total. Frequencies and intervals are hidden along with their counts.
- Table D gives χ² and P only. Genotype counts are not saved, because a small homozygote count could be recovered from them.
- Figure 1 draws hidden cells as one hatched segment and leaves out ancestry groups where a needed cell is hidden.
- Counts printed along the participant funnel in `01` are shown only where no step can be subtracted from its neighbour to reveal 1 to 19 people.

This repository contains no participant-level or restricted data.

**Residual cross-table risk.** The hiding rule works within each table. Some values can still be bounded by combining tables. For example, rs3842752-A sits almost only on AAT, so Table A's rs3842752-A frequency closely bounds AAT where Table B hides it (MID). Before publishing Tables A, B and E side by side, check that no hidden cell can be narrowed to fewer than 20 copies across tables. The simplest fix is to leave MID out of the three-variant table (Table B).

## Inputs

- Cohort Builder exports for cases and controls, each with a `person_id` column.
- All of Us CDR v9 short-read auxiliary files under `gs://vwb-aou-datasets-controlled/v9/wgs/short_read/snpindel/aux/`: `ancestry/ancestry_preds.tsv`, `qc/flagged_samples.tsv`, `relatedness/relatedness_flagged_samples.tsv`, `phasing/chr11.aou.v9.phased.filtered.vcf.bgz`. Requester-pays, so the Workbench billing project is used.

## Notes

- **Changes from the original notebook.** The computations are unchanged. Hardy–Weinberg now reports P values with the 0.05/18 threshold, where the notebook flagged χ² > 10.83. Both flag the same cells: AMR at rs689 and rs3842753. Wilson intervals are clamped to the 0 to 1 range. Table E applies the same hiding rule as Table B, where the notebook hid the small cells by hand, so the shown cells no longer reveal the hidden ones' sum. Results are no longer copied to the workspace bucket.
- **Tests.** Every script was run end to end on a simulated phased VCF, ancestry, QC and relatedness files and cohort exports. The simulation checked that simulated frequencies are recovered (TGG 0.261 in AFR), that a simulated admixed group fails Hardy–Weinberg, and that every output is suppressed.

## Environment

All of Us Researcher Workbench 2.0, Python 3 (`/opt/conda/envs/jupyter`).

```bash
conda install -y -n jupyter -c conda-forge -c bioconda bcftools
```

Python packages: pandas, numpy, scipy, matplotlib.
