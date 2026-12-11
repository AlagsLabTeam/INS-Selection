"""01. Participants with PacBio HiFi long reads.

Starts from the 357,933-participant short-read analysis set (with its SNP haplotypes)
and keeps participants with PacBio HiFi data (Revio, Sequel II, Sequel IIe) who are
not flagged by the All of Us long-read QC. Oxford Nanopore samples are left out
because repeat lengths are less accurate on that platform.

Writes ins/lr_people.tsv (participant-level, stays in the Workbench).
Expected: 7,800 participants.
"""

import pandas as pd

import common

lr = common.setup()

hap = common.reorder_haplotypes(pd.read_csv(common.HAPLOTYPES, sep="\t"))
hap["person_id"] = hap["person_id"].astype(str)

lrm = common.read_lr("manifest.tsv", sep="\t")
qc = common.read_lr("longreads.samples_flagged_by_qc.tsv", sep="\t")
print("platform names in manifest:", sorted(lrm["platform"].dropna().unique()))

lrm["person_id"] = lrm["research_id"].astype(str)
lrm = lrm[~lrm["person_id"].isin(set(qc["participant"].astype(str)))]
lrm = lrm[lrm["platform"].isin(lr.PACBIO)]
lrm["bam_uri"] = lrm["grch38_haplotagged_bam"].fillna(lrm["grch38_bam"])

lrp = hap.merge(lrm[["person_id", "platform", "bam_uri", "grch38_trgt_vcf"]]
                .drop_duplicates("person_id"), on="person_id")
lrp[["person_id", "ancestry_pred", "hap_pair", "bam_uri", "platform", "grch38_trgt_vcf"]].to_csv(
    common.PEOPLE, sep="\t", index=False)
print("PacBio long-read participants in the analysis set:", len(lrp))
