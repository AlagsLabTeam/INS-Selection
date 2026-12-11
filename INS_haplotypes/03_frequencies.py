"""03. Allele and haplotype frequencies by genetic ancestry (Tables A and B).

Frequencies are the proportion of chromosomes within each ancestry group, with 95%
Wilson intervals, for all participants and for controls only. Within each table
cells below 20 are hidden, plus extra cells until no hidden cell can be recovered
by subtraction; frequencies and intervals are hidden with their counts.

Table B uses the manuscript order rs689, rs3842752, rs3842753: TGG (risk), AAT, AGT,
the two discordant haplotypes TGT and AGG, and all others pooled.

Saves tableA_allele_freq_{all,controls}.tsv and tableB_haplotype_freq_{all,controls}.tsv.
Expected (all participants): rs689-T 0.2657 in AFR; TGG 0.2621 in AFR and 0.7184 in EUR.
"""

import pandas as pd

import common

common.setup()
per = common.read_person()
HAPS = ["TGG", "AAT", "AGT", "TGT", "AGG"]


def build(df, label):
    arows, hrows = [], []
    for anc in common.ANC:
        d = df[df["ancestry_pred"] == anc]
        n = len(d)
        h = pd.concat([d["hap1"], d["hap2"]], ignore_index=True)
        n2 = len(h)
        for i, (snp, a, other) in enumerate(common.SNP_ALLELE):
            k = int((h.str[i] == a).sum())
            hid = common.safe_hide({a: k, other: n2 - k})
            lo, hi = common.wilson(k, n2)
            arows.append({"set": label, "ancestry": anc.upper(), "snp": snp, "allele": a,
                          "N_people": n, "N_chrom": n2,
                          "count": "<20" if a in hid else k,
                          "count_other": "<20" if other in hid else n2 - k,
                          "freq": None if hid else k / n2,
                          "ci_low": None if hid else lo, "ci_high": None if hid else hi})
        vc = h.map(common.to_manuscript).value_counts()
        counts = {x: int(vc.get(x, 0)) for x in HAPS}
        counts["other"] = n2 - sum(counts.values())
        hid = common.safe_hide(counts)
        for x, v in counts.items():
            lo, hi = common.wilson(v, n2)
            hrows.append({"set": label, "ancestry": anc.upper(), "haplotype": x,
                          "N_people": n, "N_chrom": n2,
                          "count": ("<20" if 0 < v < 20 else "hidden") if x in hid else v,
                          "freq": None if x in hid else v / n2,
                          "ci_low": None if x in hid else lo, "ci_high": None if x in hid else hi})
    return pd.DataFrame(arows), pd.DataFrame(hrows)


def wide(t, rowkey):
    t = t.copy()
    t["cell"] = t.apply(lambda r: "hidden" if pd.isna(r["freq"])
                        else f"{r['freq']:.4f} ({r['ci_low']:.4f}-{r['ci_high']:.4f})", axis=1)
    return t.pivot(index=rowkey, columns="ancestry", values="cell")[[a.upper() for a in common.ANC]]


for label, df in [("all", per), ("controls", per[per["group"] == "control"])]:
    A, B = build(df, label)
    common.save(A, f"tableA_allele_freq_{label}.tsv")
    common.save(B, f"tableB_haplotype_freq_{label}.tsv")
    ns = A.drop_duplicates("ancestry").set_index("ancestry")["N_people"]
    print(f"\n===== {label.upper()} =====")
    print("N people:", ", ".join(f"{k} {v}" for k, v in ns.items()))
    print("\nTable A: allele frequency (95% CI)")
    print(wide(A.assign(key=A["snp"] + "-" + A["allele"]), "key").to_string())
    print("\nTable B: haplotype frequency (95% CI), order rs689-rs3842752-rs3842753")
    print(wide(B, "haplotype").reindex(HAPS + ["other"]).to_string())
print("\nsaved under", common.RESULTS)
