"""04. Cross-check of allele lengths against PacBio TRGT.

For up to 34 analysis-set participants per main haplotype pair, reads the two allele
lengths (AL field) from the TRGT record covering the INS VNTR and compares them with
our lengths, both sorted short to long, so no phasing is needed. TRGT's region ends
3 bp before ours, so a median difference of about -3 bp is expected.

Only the number of participants compared is reported, not the number sampled or
skipped, so the small number skipped cannot be recovered by subtraction.
Expected: 189 participants, 378 alleles, Spearman 0.967, median difference -3 bp.
"""

import subprocess

import pandas as pd
from scipy.stats import spearmanr

import common

lr = common.setup()
okk2 = common.read_analysis_set()
uri = common.read_people().set_index("person_id")["grch38_trgt_vcf"]


def trgt_lengths(vcf):
    """Allele lengths (bp) from the TRGT record that covers the INS VNTR, or None."""
    r = subprocess.run(["bcftools", "query", "-r", "chr11:2161500-2162050",
                        "-f", "%POS\t%INFO/END[\t%GT\t%AL]\n", vcf], capture_output=True, text=True)
    for line in r.stdout.strip().splitlines():
        f = line.split("\t")
        if len(f) < 4 or not (int(f[0]) <= 2161600 and int(f[1]) >= 2161950):
            continue
        al = [int(v) for v in f[3].split(",") if v.isdigit()]
        return sorted(al) if len(al) == 2 else None
    return None


two = okk2.groupby("person_id").agg(pair=("sr_hap_pair", "first"), n=("allele", "size"))
two = two[(two["n"] == 2) & two["pair"].isin(common.MAIN_PAIRS)]
samp = two.groupby("pair", group_keys=False).apply(lambda g: g.sample(min(len(g), 34), random_state=5))

lr.refresh_token()
rows = []
for i, pid in enumerate(samp.index):
    if i and i % 40 == 0:
        lr.refresh_token()
    u = uri.get(pid)
    if not isinstance(u, str):
        continue
    t = trgt_lengths(u)
    if t is None:
        continue
    ours = sorted(okk2.loc[okk2["person_id"] == pid, "vntr_bp"])
    for k in range(2):
        rows.append({"person_id": pid, "ours_bp": ours[k], "trgt_bp": t[k]})
cmp_ = pd.DataFrame(rows)
cmp_["diff_bp"] = cmp_["trgt_bp"] - cmp_["ours_bp"]

out = {"participants compared": cmp_["person_id"].nunique(),
       "alleles compared": len(cmp_),
       "Spearman, TRGT vs ours": round(spearmanr(cmp_["trgt_bp"], cmp_["ours_bp"])[0], 4),
       "median difference, TRGT minus ours (bp)": cmp_["diff_bp"].median()}
for k, v in out.items():
    print(f"{k}: {v}")
res = [{"measure": k, "value": v} for k, v in out.items()]
for label, sub in [("short alleles (ours < 64 repeats)", cmp_[cmp_["ours_bp"] < 64 * 14]),
                   ("long alleles (ours >= 64 repeats)", cmp_[cmp_["ours_bp"] >= 64 * 14])]:
    if len(sub) < 20:
        print(f"  {label}: fewer than 20 alleles")
        continue
    ad = (sub["diff_bp"] - cmp_["diff_bp"].median()).abs()
    vals = {"alleles": len(sub), "median absolute difference (bp)": round(ad.median()),
            "within 1 repeat unit": round((ad <= 14).mean(), 3), "within 2 units": round((ad <= 28).mean(), 3)}
    print(f"  {label}: " + " | ".join(f"{k} {v}" for k, v in vals.items()))
    res += [{"measure": f"{label}: {k}", "value": v} for k, v in vals.items()]
print("\nsaved:", common.save_table(pd.DataFrame(res), "trgt_comparison.tsv"))
