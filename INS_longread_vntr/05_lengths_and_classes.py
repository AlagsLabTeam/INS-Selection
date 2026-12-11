"""05. Repeat count by haplotype and ancestry, class shares, and the dropout bounds.

A. Repeat count (median, IQR, 5th to 95th percentiles) by haplotype and ancestry.
   Participant counts are participants with at least one called allele of that
   haplotype. Summary statistics are per allele.
B. Share of alleles in each conventional class, by haplotype and by haplotype and ancestry.
C. Sensitivity: AGT shares without alleles called from a single read.
D. Bounds on the AGT class III share if heterozygotes' missing AGT alleles were all
   short or all long, and a worst-case bound treating every AGT copy of every
   participant outside the analysis set as missing.
E. Alleles above 230 repeats (pooled count only), and the AGT peak check
   (Gaussian mixtures, BIC) on alleles up to 230 repeats. Peaks with fewer than 20
   alleles are not shown.

Saves suppressed tables to ins/results/tables/.
"""

import pandas as pd

import common

lr = common.setup()
people = common.read_people()
okk2 = common.read_analysis_set()
alle2 = pd.read_csv(common.ALLELES_V2, sep="\t", dtype={"person_id": str})
per = common.call_status(lr, alle2, people)

# ---------------------------------------------------------------- A and B
A = lr.summarise(okk2)
B1 = lr.class_share(okk2, by=("lr_hap",))
B2 = lr.class_share(okk2, by=("lr_hap", "ancestry_pred"))
print("A. repeat count by haplotype and ancestry\n", A.to_string(index=False))
print("\nB. share of alleles in each conventional class\n", B1.to_string(index=False))
print("\n", B2.to_string(index=False))

# ---------------------------------------------------------------- C
C = lr.class_share(okk2[(okk2["lr_hap"] == "AGT") & (okk2["n_reads"] >= 2)], by=("lr_hap", "ancestry_pred"))
print("\nC. sensitivity: AGT without single-read alleles\n", C.to_string(index=False))

# ---------------------------------------------------------------- D
iii = okk2.assign(iii=okk2["repeats"].round().between(141, 209))
dis = per[per["lr_pair"].notna() & ~per["agree"]].copy()
dis["missed"] = [next((x for x in s.split("/") if x not in l.split("/")), None)
                 for s, l in zip(dis["sr_hap_pair"], dis["lr_pair"])]
nu = per[~per["usable"]].copy()
nu["miss_agt"] = nu["sr_hap_pair"].str.split("/").apply(lambda s: sum(x == "AGT" for x in s))

D = []
print("\nD. AGT class III share: observed, and if missing AGT alleles were all short or all long")
for bound, label in [("dropout", "heterozygotes missing an AGT allele"),
                     ("worst case", "every AGT copy of every participant outside the analysis set")]:
    print(f"  {bound} ({label}):")
    for anc in ["all", "afr", "amr", "eur"]:
        a = iii[iii["lr_hap"] == "AGT"]
        if bound == "dropout":
            m = dis[dis["missed"] == "AGT"]
            m = m if anc == "all" else m[m["anc"] == anc]
            n_m = len(m)
        else:
            m = nu if anc == "all" else nu[nu["anc"] == anc]
            n_m = int(m["miss_agt"].sum())
        if anc != "all":
            a = a[a["ancestry_pred"] == anc]
        n_obs, n_iii = len(a), int(a["iii"].sum())
        row = {"bound": bound, "ancestry": anc}
        if a["person_id"].nunique() < 20:
            row["note"] = "hidden"
        elif 0 < n_m < 20:
            row.update({"observed": round(n_iii / n_obs, 3), "note": "fewer than 20 missing AGT alleles, bounds not shown"})
        else:
            row.update({"observed": round(n_iii / n_obs, 3),
                        "if missing all short": round(n_iii / (n_obs + n_m), 3),
                        "if missing all long": round((n_iii + n_m) / (n_obs + n_m), 3)})
        print("   ", row)
        D.append(row)

# ---------------------------------------------------------------- E
n_big = int((okk2["repeats"] > 230).sum())
print("\nE. alleles above 230 repeats (all haplotypes pooled):", common.k20(n_big))
print("AGT peak check, alleles up to 230 repeats (lower BIC = better fit)")
E = []
for anc in ["all", "afr", "amr", "eur"]:
    x = okk2[(okk2["lr_hap"] == "AGT") & (okk2["repeats"] <= 230)]
    if anc != "all":
        x = x[x["ancestry_pred"] == anc]
    res = lr.mixture_bic(x["repeats"], k_max=4)
    small = res["weights"].apply(lambda w: min(w) * len(x) < 20)
    res["means"] = res["means"].astype(object)
    res["weights"] = res["weights"].astype(object)
    res.loc[small, ["means", "weights"]] = "has a peak with <20 alleles, not shown"
    print("\n", anc, "| AGT participants:", x["person_id"].nunique())
    print(res.to_string(index=False))
    E.append(res.assign(ancestry=anc, participants=x["person_id"].nunique()))

for df, name in [(A, "A_repeats_by_haplotype_ancestry.tsv"), (B1, "B_class_share_by_haplotype.tsv"),
                 (B2, "B_class_share_by_haplotype_ancestry.tsv"), (C, "C_agt_without_single_read.tsv"),
                 (pd.DataFrame(D), "D_agt_class_iii_bounds.tsv"), (pd.concat(E), "E_agt_peak_check.tsv")]:
    common.save_table(df, name)
pd.DataFrame([{"measure": "alleles above 230 repeats, all haplotypes", "value": common.k20(n_big)}]).pipe(
    common.save_table, "E_very_long_alleles.tsv")
print("\nsaved tables A to E under", common.RESULTS + "/tables/")
