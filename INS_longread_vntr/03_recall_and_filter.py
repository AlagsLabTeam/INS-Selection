"""03. Final allele calls and the analysis set.

Redoes the allele calls from the saved per-read lengths (no fetching) with the final
calling rules, including the rule that accepts one read for a haplotype when the
participant's short-read genotype is heterozygous. Keeps participants with both
alleles called whose long-read haplotype pair matches their short-read pair.

Also reports who is lost and why: by ancestry, platform and haplotype pair, and
on Revio alone, African versus other ancestry within each pair.

Writes ins/lr_all_alleles_v2.tsv and ins/lr_all_alleles_v2_analysis.tsv
(participant-level). Expected: 7,220 of 7,800 with two alleles, 6,782 usable.
"""

import numpy as np
import pandas as pd

import common

lr = common.setup()
people = common.read_people()

alle2 = lr.recall(common.ALLELES, people)
alle2.to_csv(common.ALLELES_V2, sep="\t", index=False)
alle2 = pd.read_csv(common.ALLELES_V2, sep="\t", dtype={"person_id": str})

ok2 = alle2[alle2["allele"] > 0]
per = common.call_status(lr, alle2, people)
print("participants with 2 alleles:", int(per["ok"].sum()), "of", len(per))
print("haplotype agreement (among those with alleles):", round(per.loc[per["lr_pair"].notna(), "agree"].mean(), 4))
print("alleles called from a single read:", common.k20(int((ok2["n_reads"] == 1).sum())))

usable = set(per.index[per["usable"]])
okk2 = ok2[ok2["person_id"].isin(usable) & ok2["lr_hap"].isin(common.HAPS)]
okk2.to_csv(common.ANALYSIS_SET, sep="\t", index=False)
print("\nusable participants (analysis set):", int(per["usable"].sum()), "of", len(per))


def share_not_usable(g):
    nb, ng = int((~g["usable"]).sum()), int(g["usable"].sum())
    if ng >= 20 and nb >= 20:
        return round(nb / len(g), 3)
    if ng >= 20 and nb == 0:
        return 0.0
    return "fewer than 20 not usable" if ng >= 20 else "hidden"


rows = []
for label, cols in [("ancestry", "anc"), ("platform", "platform"), ("ancestry and platform", ["anc", "platform"])]:
    print(f"\nshare NOT usable, by {label}:")
    for key, g in per.groupby(cols):
        s = share_not_usable(g)
        print(" ", key, s)
        rows.append({"by": label, "group": key if isinstance(key, str) else " / ".join(key), "share_not_usable": s})
print("\nshare NOT usable, main haplotype pairs:")
for hp in common.MAIN_PAIRS:
    s = share_not_usable(per[per["sr_hap_pair"] == hp])
    print(" ", hp, s)
    rows.append({"by": "haplotype pair", "group": hp, "share_not_usable": s})

print("\nshare of participants on Sequel II, by ancestry:")
for anc, g in per.groupby("anc"):
    n2 = int((g["platform"] == "sequel2").sum())
    print(" ", anc, round(n2 / len(g), 3) if n2 >= 20 and len(g) - n2 >= 20 else "hidden")

print("\nshare NOT usable on Revio only, African vs other ancestry, within each haplotype pair:")
rv = per[per["platform"] == "revio"].assign(grp=lambda d: np.where(d["anc"] == "afr", "afr", "non-afr"))
for hp in common.MAIN_PAIRS:
    g = rv[rv["sr_hap_pair"] == hp]
    shown = {grp: share_not_usable(gg) for grp, gg in g.groupby("grp")}
    print(" ", hp, shown)
    for grp, s in shown.items():
        rows.append({"by": "Revio, haplotype pair and African vs other", "group": f"{hp} {grp}", "share_not_usable": s})

print("\nsaved:", common.save_table(pd.DataFrame(rows), "usability.tsv"))
