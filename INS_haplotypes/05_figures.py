"""05. Figures: haplotype frequencies by ancestry, and LD heatmaps.

Figure 1. (A) Frequencies of TGG, AAT, AGT and all other haplotypes by ancestry
group, ordered by TGG frequency. Cells hidden in Table B are drawn as one hatched
segment, so the figure cannot reveal more than the table. (B) Share of protective
chromosomes (AAT or AGT) that carry rs3842752-A, that is AAT / (AAT + AGT); groups
where either is hidden in Table B are left out.
Figure 2. Lower triangle r2, upper triangle |D'|, one panel per ancestry group (Table C).

Run after 03 and 04. Saves to ins/results/haplotypes/.
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import common

common.setup()
B = pd.read_csv(os.path.join(common.RESULTS, "tableB_haplotype_freq_all.tsv"), sep="\t")
C = pd.read_csv(os.path.join(common.RESULTS, "tableC_LD.tsv"), sep="\t")

f = B.pivot(index="haplotype", columns="ancestry", values="freq")
ORDER = f.loc["TGG"].sort_values().index.tolist()          # lowest TGG frequency first
MAIN = ["TGG", "AAT", "AGT"]
other = f.drop(index=MAIN)                                  # TGT, AGG and the pooled rest
cols = {"TGG": "#B03A2E", "AAT": "#1B6E8C", "AGT": "#7FB3C8", "Other": "#BDBDBD"}

fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 5.0), gridspec_kw={"wspace": 0.3})
bot = np.zeros(len(ORDER))
for hp in MAIN + ["Other"]:
    if hp == "Other":
        v = np.array([other[a].sum(skipna=True) for a in ORDER])   # shown rare cells only
    else:
        v = f.loc[hp, ORDER].fillna(0).values
    a1.bar(ORDER, v, bottom=bot, color=cols[hp], edgecolor="white", linewidth=0.6,
           label="TGG (risk)" if hp == "TGG" else hp)
    bot += v
gap = 1 - bot
a1.bar(ORDER, np.where(gap > 1e-9, gap, 0), bottom=bot, color="white", edgecolor="#888888",
       hatch="////", linewidth=0.4, label="hidden (<20 or protects a small cell)")
a1.set_ylim(0, 1)
a1.set_ylabel("Haplotype frequency")
a1.set_title("A. INS haplotypes (rs689-rs3842752-rs3842753)", fontsize=10, loc="left")
a1.legend(fontsize=7.5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=3)

ok = [a for a in ORDER if pd.notna(f.loc["AAT", a]) and pd.notna(f.loc["AGT", a])]
share = (f.loc["AAT", ok] / (f.loc["AAT", ok] + f.loc["AGT", ok])) * 100
a2.bar(ok, share.values, color="#1B6E8C", edgecolor="white", linewidth=0.6)
for i, v in enumerate(share.values):
    a2.text(i, v + 1.5, f"{v:.0f}%", ha="center", fontsize=8)
a2.set_ylim(0, 100)
a2.set_ylabel("Percent of protective chromosomes")
a2.set_title("B. Protective chromosomes carrying rs3842752-A", fontsize=10, loc="left")
left_out = [a for a in ORDER if a not in ok]
if left_out:
    a2.text(0.99, 0.97, "not shown (hidden in Table B): " + ", ".join(left_out), transform=a2.transAxes,
            ha="right", va="top", fontsize=7, color="#666666")
for ax in (a1, a2):
    ax.spines[["top", "right"]].set_visible(False)
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(common.RESULTS, f"fig1_ins_haplotype_frequencies.{ext}"), dpi=300, bbox_inches="tight")
plt.close(fig)

SN = ["rs689", "rs3842753", "rs3842752"]
fig, axes = plt.subplots(2, 3, figsize=(10.5, 7), gridspec_kw={"wspace": 0.15, "hspace": 0.45})
for ax, anc in zip(axes.ravel(), ORDER):
    sub = C[C["ancestry"] == anc].set_index("pair")
    M = np.full((3, 3), np.nan)
    for i in range(3):
        M[i, i] = 1.0
        for j in range(i + 1, 3):
            k = f"{SN[i]}-{SN[j]}"
            M[j, i] = sub.loc[k, "r2"]
            M[i, j] = abs(sub.loc[k, "Dprime"])
    im = ax.imshow(M, vmin=0, vmax=1, cmap="YlOrRd")
    for i in range(3):
        for j in range(3):
            ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=8,
                    color="black" if M[i, j] < 0.6 else "white")
    ax.set_xticks(range(3))
    ax.set_yticks(range(3))
    ax.set_xticklabels(SN, rotation=45, ha="right", fontsize=7)
    ax.set_yticklabels(SN if ax in axes[:, 0] else [], fontsize=7)
    ax.set_title(anc, fontsize=10)
fig.suptitle("Lower triangle r², upper triangle |D′|", fontsize=9, y=0.02)
fig.colorbar(im, ax=axes, shrink=0.6, label="r² or |D′|")
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(common.RESULTS, f"fig2_ins_LD_by_ancestry.{ext}"), dpi=300, bbox_inches="tight")
plt.close(fig)
print("saved fig1_ins_haplotype_frequencies and fig2_ins_LD_by_ancestry (png, pdf) under", common.RESULTS)
