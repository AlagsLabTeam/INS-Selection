# Long-read sequencing of the *INS* VNTR (All of Us)

Code for the Methods section "Long-read sequencing of the *INS* VNTR". It measures INS VNTR length on each PacBio HiFi read that also carries rs689, rs3842752 and rs3842753, so every allele's repeat count and SNP haplotype come from the same molecule. It then summarises repeat count and VNTR class by haplotype (TGG, AGT, AAT) and ancestry, and makes Figure 1d and 1e.

| Methods section | Folder | Scripts |
|---|---|---|
| Long-read sequencing of the *INS* VNTR | `aou_longread_vntr/` | Participant selection, per-read VNTR length and allele calling, analysis set, TRGT cross-check, repeat count and class shares with dropout bounds, Figure 1d and 1e, repeat-unit composition |

## Scripts

Run in order, from any folder. Each script moves to the working folder itself (`/home/jupyter` by default, set `INS_WORKDIR` to change it).

| Script | What it does | Expected result in All of Us CDR v9 |
|---|---|---|
| `01_select_participants.py` | Keeps participants in the short-read analysis set with PacBio HiFi data (Revio, Sequel II, Sequel IIe) who are not flagged by long-read QC. Oxford Nanopore samples are excluded | 7,800 participants |
| `02_call_alleles.py` | For each participant, measures VNTR length and the three SNP alleles on every spanning read, and calls two alleles. Takes several hours, so run it in a Terminal with `nohup` (command in the script header). Restartable | All 7,800 processed |
| `03_recall_and_filter.py` | Redoes the calls from the saved per-read lengths with the final rules and keeps participants with both alleles called whose long-read haplotype pair matches their short-read pair. Reports losses by ancestry, platform and haplotype pair | 7,220 with two alleles, haplotype agreement 0.939, 6,782 in the analysis set |
| `04_trgt_comparison.py` | Compares allele lengths with PacBio TRGT calls | 189 participants, Spearman 0.967, median difference −3 bp |
| `05_lengths_and_classes.py` | Repeat count by haplotype and ancestry, class shares, a sensitivity analysis without single-read alleles, dropout bounds, alleles above 230 repeats, AGT peak check | AGT class shares 0.450 (I), 0.209 (II), 0.324 (III) |
| `06_figures.py` | Figure 1d, the supplementary figure by ancestry, Figure 1e, source data and AGT class counts | 2,716 AGT alleles from 2,117 participants |
| `07_repeat_composition.py` | Tiles a sample of alleles with the 14-bp unit to check repeat purity, and compares the order of unit variants between groups | 261 alleles with a sequence |

`ins_vntr_longread.py` holds the measurement and calling code. `common.py` holds shared paths and helpers. Each script stops if `ins_vntr_longread.py` is not the tested version (md5 `2863e938910ef9ada548f57a96a3e5a3`).

## Definitions

- **Coordinates:** GRCh38. VNTR chr11:2,161,570–2,161,976 (407 bp of a 14-bp unit, `ACCCCTGTCCCCAC`, in the reference, a class I allele). rs689 chr11:2,160,994, rs3842752 chr11:2,159,843, rs3842753 chr11:2,159,830.
- **Haplotypes** are named by forward-strand alleles at rs689, rs3842752 and rs3842753, in that order.
- **Repeat count** is VNTR length in bp divided by 14 and is analysed as a continuous variable.
- **Classes** are assigned only after measurement: I 26–63, II 64–140, III 141–209 repeats, other outside these ranges.
- **Calling rules:** each allele gets the median length of reads with its haplotype. At least two reads are required, or one read when the short-read genotype is heterozygous. A participant homozygous for a haplotype is split into two alleles only where read lengths show a clear gap. No call is made when reads from one haplotype disagree by more than 20 repeats and more than 30% of the shorter length.
- **Counts:** participant counts are participants with at least one called allele of a haplotype. Shares and summary statistics are per allele, so homozygotes contribute two alleles.

## Inputs

- `ins/ins_haplotypes_person.tsv.gz`: short-read SNP haplotypes and genetic ancestry for the 357,933-participant analysis set, made by `aou_haplotypes/02_extract_haplotypes.py`. It uses the order rs689, rs3842753, rs3842752, which `common.reorder_haplotypes()` converts.
- All of Us long-read release, CDR v9: `gs://vwb-aou-datasets-controlled/v9/wgs/long_read/` (`manifest.tsv`, `longreads.samples_flagged_by_qc.tsv`, GRCh38 pbmm2 BAMs and TRGT VCFs). Requester-pays, so the Workbench billing project is used.

## Data protection

The code runs only inside the All of Us Researcher Workbench with Controlled Tier access. Scripts write participant-level working files under `ins/` in the Workbench, which never leave it. Everything printed, and everything under `ins/results/`, is aggregated and suppressed under the All of Us Data and Statistics Dissemination Policy:

- No count from 1 to 19 is shown. Extra cells are hidden where a suppressed value could otherwise be recovered by subtraction from a total or across tables.
- Figure 1e hides every class that the class-share table (table B from `05_lengths_and_classes.py`) hid, so the two cannot be combined to recover a small count.
- Figure bins with fewer than 20 participants are left blank, and shares are rounded to 2 decimals.
- No minimum or maximum values are reported.

This repository contains no participant-level or restricted data.

## Notes

- **Figure 1e safeguards.** `06_figures.py` adds two checks to the panel e code used for the manuscript. A bar is left out when its guaranteed minimum would not be positive, or when its hidden block cannot reach 20 participants. Neither case occurs in the All of Us data, so no reported value changes. The checks stop the code failing, or drawing an impossible bar, on smaller datasets.
- **Expected failure message.** A few participants show `attempt to get argmax of an empty sequence` in `ins/lr_all_alleles.tsv`. These are heterozygotes with one read for one haplotype and none for the other. They get no call, as they would under the calling rules anyway.
- **Tests.** Every script was run end to end, with the tested `ins_vntr_longread.py` and its md5 check switched on, on simulated BAMs, TRGT records and haplotypes. The simulation checked that simulated repeat lengths are recovered (AGT peaks at 45, 86 and 146 repeats) and that every output is suppressed.

## Environment

All of Us Researcher Workbench 2.0, Python 3 (`/opt/conda/envs/jupyter`). Tools installed in the Workbench:

```bash
conda install -y -n jupyter -c conda-forge -c bioconda samtools bcftools
pip install pysam
```

Python packages: pandas, numpy, scipy, scikit-learn, matplotlib, pysam.
