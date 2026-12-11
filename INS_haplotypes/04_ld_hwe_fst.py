"""04. Linkage disequilibrium, Hardy-Weinberg, two-variant haplotypes and differentiation (Tables C to F).

C. Pairwise D, D' and r2 within each ancestry group, from phased haplotypes.
D. Hardy-Weinberg per variant and ancestry group: 1-df chi-squared test on genotype
   counts (0, 1 or 2 copies of the risk allele), P < 0.05/18 (6 groups x 3 variants)
   taken as deviation. Genotype counts are not saved, because a small homozygote
   count could be recovered from them.
E. Two-variant haplotypes at rs689 and rs3842753 (TG risk, AT protective, and the
   discordant TT and AG), with 95% Wilson intervals and the same hiding rule as Table B.
F. Hudson F_ST between African-ancestry and each other group, for the TGG risk
   haplotype and (F2) for each variant's risk or minor allele. Not compared with a
   genome-wide F_ST distribution.

Expected: r2 rs689-rs3842752 0.0394 in AFR; chi2 37.76 at rs689 in AMR;
F_ST for TGG, AFR vs EUR 0.3447.
"""

import pandas as pd
from scipy.stats import chi2 as chi2_dist

import common

common.setup()
per = common.read_person()
PAIRS = [(0, 1), (0, 2), (1, 2)]
BONF = 0.05 / (len(common.ANC) * len(common.SNP_IDX))

ld_rows, hwe_rows, two_rows, fst_rows = [], [], [], []
freq = {}
for anc in common.ANC:
    d = per[per["ancestry_pred"] == anc]
    h = pd.concat([d["hap1"], d["hap2"]], ignore_index=True)
    n2 = len(h)
    freq[anc] = {"TGG": ((h.str[:3] == "TGG").mean(), n2)}
    for name, i, a in common.SNP_IDX:
        freq[anc][name] = ((h.str[i] == a).mean(), n2)

    # C. LD per pair
    for i, j in PAIRS:
        ni, _, ai = common.SNP_IDX[i]
        nj, _, aj = common.SNP_IDX[j]
        pA, pB = (h.str[i] == ai).mean(), (h.str[j] == aj).mean()
        pAB = ((h.str[i] == ai) & (h.str[j] == aj)).mean()
        D = pAB - pA * pB
        dmax = (min(pA * (1 - pB), (1 - pA) * pB) if D > 0 else min(pA * pB, (1 - pA) * (1 - pB)))
        ld_rows.append({"ancestry": anc.upper(), "pair": f"{ni}-{nj}", "allele_pair": f"{ai}/{aj}",
                        "N_chrom": n2, "freq_A": round(pA, 4), "freq_B": round(pB, 4), "D": round(D, 5),
                        "Dprime": round(D / dmax, 4) if dmax > 0 else float("nan"),
                        "r2": round(D * D / (pA * (1 - pA) * pB * (1 - pB)), 4)})

    # D. Hardy-Weinberg per variant
    for name, i, a in common.SNP_IDX:
        cop = (d["hap1"].str[i] == a).astype(int) + (d["hap2"].str[i] == a).astype(int)
        o = [int((cop == k).sum()) for k in (0, 1, 2)]
        n = sum(o)
        p = (2 * o[2] + o[1]) / (2 * n)
        e = [n * (1 - p) ** 2, 2 * n * p * (1 - p), n * p * p]
        chi2 = sum((oo - ee) ** 2 / ee for oo, ee in zip(o, e) if ee > 0)
        pval = chi2_dist.sf(chi2, 1)
        hwe_rows.append({"ancestry": anc.upper(), "snp": name, "allele": a, "N_people": n,
                         "chi2_1df": round(chi2, 2), "P": float(f"{pval:.3g}"),
                         "deviation_P_below_0.05_over_18": "yes" if pval < BONF else ""})

    # E. two-variant haplotypes (rs689 + rs3842753)
    vc = h.str[:2].value_counts()
    counts = {x: int(vc.get(x, 0)) for x in ["TG", "AT", "TT", "AG"]}
    hid = common.safe_hide(counts)
    for x, k in counts.items():
        lo, hi = common.wilson(k, n2)
        shown = x not in hid
        two_rows.append({"ancestry": anc.upper(), "haplotype2": x, "N_chrom": n2,
                         "count": k if shown else ("<20" if 0 < k < 20 else "hidden"),
                         "freq": round(k / n2, 5) if shown else None,
                         "ci_low": round(lo, 5) if shown else None, "ci_high": round(hi, 5) if shown else None})

# F. differentiation from AFR: risk haplotype (F) and each variant (F2)
RISK = {name: a for name, _, a in common.SNP_IDX}
for key in ["TGG"] + list(RISK):
    pA, nA = freq["afr"][key]
    for anc in common.ANC[1:]:
        p, n = freq[anc][key]
        row = {"comparison": f"AFR vs {anc.upper()}", "freq_AFR": round(pA, 4), "freq_other": round(p, 4),
               "Fst_Hudson": round(common.hudson_fst(pA, nA, p, n), 4)}
        if key == "TGG":
            row.update({"marker": "TGG haplotype", "diff": round(p - pA, 4), "ratio": round(p / pA, 2)})
        else:
            row["marker"] = f"{key}-{RISK[key]}"
        fst_rows.append(row)

LD, HWE, TWO, FST = (pd.DataFrame(x) for x in (ld_rows, hwe_rows, two_rows, fst_rows))
F1 = FST[FST["marker"] == "TGG haplotype"][["comparison", "freq_AFR", "freq_other", "diff", "ratio", "Fst_Hudson"]]
F2 = FST[FST["marker"] != "TGG haplotype"][["marker", "comparison", "freq_AFR", "freq_other", "Fst_Hudson"]]
for nm, t in [("tableC_LD.tsv", LD), ("tableD_HWE.tsv", HWE), ("tableE_twoSNP_haplotypes.tsv", TWO),
              ("tableF_differentiation.tsv", F1), ("tableF2_allele_differentiation.tsv", F2)]:
    common.save(t, nm)

cols = [a.upper() for a in common.ANC]
print("Table C: LD by ancestry")
print(LD.pivot(index="pair", columns="ancestry", values="r2")[cols].rename_axis("r2").to_string())
print()
print(LD.pivot(index="pair", columns="ancestry", values="Dprime")[cols].rename_axis("D'").to_string())
print("\nTable D: Hardy-Weinberg (threshold P <", f"{BONF:.4f})")
print(HWE.to_string(index=False))
print("\nTable E: two-variant haplotypes (rs689-rs3842753)")
print(TWO.pivot(index="haplotype2", columns="ancestry", values="freq")[cols]
      .reindex(["TG", "AT", "TT", "AG"]).fillna("hidden").to_string())
print("\nTable F: TGG risk haplotype, differentiation from AFR")
print(F1.to_string(index=False))
print("\nTable F2: per-variant differentiation from AFR (Hudson F_ST)")
print(F2.pivot(index="marker", columns="comparison", values="Fst_Hudson").to_string())
print("\nsaved under", common.RESULTS)
