"""06. Figure 1d and 1e, the supplementary figure by ancestry, source data, and AGT class counts.

Panel d: share of alleles per 5-repeat bin for TGG, AGT and AAT, all ancestry groups
pooled. Supplementary figure: the same by ancestry (All, AFR, AMR, EUR), 10-repeat bins.
Bins with 1 to 19 participants are left blank and marked as suppressed in the source
data. Shares are rounded to 2 decimals so blank bins cannot be worked back. Alleles
above 230 repeats are not drawn.

Panel e: share of alleles in each conventional class by haplotype and ancestry.
Suppression is by participants. Every class hidden in the class-share table (table B
from 05, Table 2 of the weekly review) is also hidden here, so the two cannot be
combined to recover a small count. The hidden block
in each bar covers at least 20 participants. Where the main class was hidden only to
protect tiny classes, it is shown as a guaranteed minimum.

AGT class counts use the same hiding rules as panel e.

Saves to ins/results/fig1/.
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

import common

lr = common.setup()
okk2 = common.read_analysis_set()

# ================================================================ panel d and supplementary
os.makedirs('ins/results/fig1', exist_ok=True)
COL = {'TGG': '#E0592A', 'AGT': '#1A9E6E', 'AAT': '#2B7BD6'}      # David's Figure 1 colors
ORDER = ['TGG', 'AGT', 'AAT']
LABEL = {'TGG': 'TGG (T1D risk)', 'AGT': 'AGT', 'AAT': 'AAT (protective)'}
XMAX = 230

def binned(x, bins):
    """Share of alleles per bin (denominator: all alleles of this haplotype in this group).
    Bins with 1-19 participants are suppressed (NaN). No totals are reported. Shares are
    rounded to 2 decimals in both the figure and the source data, so that suppressed bins
    cannot be worked back from exact shares."""
    b = pd.cut(x['repeats'], bins, right=False)
    people = x.groupby(b, observed=False)['person_id'].nunique()
    share = (x.groupby(b, observed=False).size() / len(x)).round(2)
    return share.mask((people > 0) & (people < 20)), people

def draw(ax, x, h, bins, label_classes=True):
    share, _ = binned(x, bins)
    w = bins[1] - bins[0]
    ax.bar(bins[:-1], share.fillna(0).values, width=w * 0.92, align='edge', color=COL[h], lw=0)
    for edge in (63.5, 140.5):
        ax.axvline(edge, color='#999999', ls='--', lw=0.7)
    ax.set_xlim(20, XMAX)
    ax.spines[['top', 'right']].set_visible(False)
    ax.tick_params(labelsize=8)
    if label_classes:
        for xpos, lab in [(44, 'class I'), (102, 'class II'), (175, 'class III')]:
            ax.text(xpos, 1.03, lab, ha='center', va='bottom', color='#777777', fontsize=7.5,
                    transform=ax.get_xaxis_transform())
    return share

# ---- panel d: all ancestry groups pooled, one row per haplotype
bins5 = np.arange(20, XMAX + 1, 5)
fig, axes = plt.subplots(3, 1, figsize=(3.4, 4.0), sharex=True)
src = []
for i, (ax, h) in enumerate(zip(axes, ORDER)):
    x = okk2[okk2['lr_hap'] == h]
    share = draw(ax, x, h, bins5, label_classes=(i == 0))
    left = h == 'AAT'
    ax.text(0.02 if left else 0.98, 0.88, LABEL[h], transform=ax.transAxes, ha='left' if left else 'right',
            va='top', fontsize=8.5, color=COL[h], fontweight='bold')
    ax.set_ylabel('share', fontsize=8)
    n_people = x['person_id'].nunique()
    ppl = x.groupby(pd.cut(x['repeats'], bins5, right=False), observed=False)['person_id'].nunique()
    for iv_, s in share.items():
        src.append({'panel': 'd', 'haplotype': h, 'ancestry': 'All', 'participants_in_group': n_people,
                    'bin_start': iv_.left, 'bin_end_exclusive': iv_.right,
                    'share_of_alleles': 'suppressed (<20 participants)' if 0 < ppl[iv_] < 20 else round(float(s), 2)})
axes[-1].set_xlabel('VNTR repeat count (bp / 14)', fontsize=8.5)
fig.suptitle('VNTR repeat length by haplotype', fontsize=9.5, fontweight='bold', x=0.02, ha='left')
plt.tight_layout(h_pad=0.4)
for ext in ('png', 'pdf', 'svg'):
    plt.savefig(f'ins/results/fig1/fig1d_repeats_by_haplotype.{ext}', dpi=300, bbox_inches='tight')
plt.close(fig)

# ---- supplementary version: rows haplotype, columns ancestry
bins10 = np.arange(20, XMAX + 1, 10)
ancs = ['All', 'AFR', 'AMR', 'EUR']
fig, axes = plt.subplots(3, 4, figsize=(12, 6.5), sharex=True, sharey='row')
for i, h in enumerate(ORDER):
    for j, anc in enumerate(ancs):
        ax = axes[i, j]
        x = okk2[okk2['lr_hap'] == h]
        if anc != 'All':
            x = x[x['ancestry_pred'] == anc.lower()]
        ax.set_title(f'{h}, {anc}', fontsize=9, color=COL[h])
        if x['person_id'].nunique() < 20:
            ax.text(0.5, 0.5, 'fewer than 20 participants', transform=ax.transAxes, ha='center', fontsize=8)
            continue
        share = draw(ax, x, h, bins10, label_classes=False)
        n_people = x['person_id'].nunique()
        ppl = x.groupby(pd.cut(x['repeats'], bins10, right=False), observed=False)['person_id'].nunique()
        for iv_, s in share.items():
            src.append({'panel': 'supplementary', 'haplotype': h, 'ancestry': anc, 'participants_in_group': n_people,
                        'bin_start': iv_.left, 'bin_end_exclusive': iv_.right,
                        'share_of_alleles': 'suppressed (<20 participants)' if 0 < ppl[iv_] < 20 else round(float(s), 2)})
        if j == 0:
            ax.set_ylabel('share of alleles', fontsize=8.5)
for ax in axes[-1]:
    ax.set_xlabel('VNTR repeat count (bp / 14)', fontsize=8.5)
fig.suptitle('VNTR repeat count by haplotype (rows) and ancestry (columns), PacBio long reads, All of Us. '
             'Dashed lines: class boundaries (I 26-63, II 64-140, III 141-209). Bins with fewer than 20 participants left blank.',
             fontsize=9)
plt.tight_layout()
for ext in ('png', 'pdf'):
    plt.savefig(f'ins/results/fig1/figS_repeats_by_haplotype_ancestry.{ext}', dpi=300, bbox_inches='tight')
plt.close(fig)

src = pd.DataFrame(src)
src.to_csv('ins/results/fig1/fig1d_source_data.csv', index=False)
n_long = int((okk2['repeats'] > XMAX).sum())
print('saved: ins/results/fig1/ (panel d png/pdf/svg, supplementary png/pdf, fig1d_source_data.csv)')
print('alleles above', XMAX, 'repeats (not drawn, all haplotypes pooled):', '<20' if 0 < n_long < 20 else n_long)
print('suppressed bins in panel d:', int((src.query("panel == 'd'")['share_of_alleles'] == 'suppressed (<20 participants)').sum()),
      'of', int((src['panel'] == 'd').sum()))

# ================================================================ panel e
os.makedirs('ins/results/fig1', exist_ok=True)
COL = {'TGG': '#E0592A', 'AGT': '#1A9E6E', 'AAT': '#2B7BD6'}
CLS = ['I', 'II', 'III', 'other']
CCOL = {'I': '#F3CD8E', 'II': '#C9A3DB', 'III': '#5E3C8F', 'other': '#B5B5B5'}
ORDER, ANCS = ['TGG', 'AGT', 'AAT'], ['All', 'AFR', 'AMR', 'EUR']

r_ = okk2['repeats'].round()
d = okk2.assign(cls=np.select([r_.between(26, 63), r_.between(64, 140), r_.between(141, 209)],
                              ['I', 'II', 'III'], 'other'))

def bar_values(x):
    """Percent of alleles per class for one bar. Hides every class with 1-19 participants AND every
    class that Table 2 already hid (so panel e and Table 2 together cannot reveal a small count).
    If the only non-zero class left is the main class, it is shown as a guaranteed minimum instead.
    Returns (None, None) when no safe version of the bar exists (the minimum would not be
    positive, or the hidden block cannot reach 20 participants). In the All of Us data this
    never happens, so these two checks do not change any reported value."""
    n = len(x)
    alle = x['cls'].value_counts().reindex(CLS, fill_value=0)
    ppl = x.groupby('cls')['person_id'].nunique().reindex(CLS, fill_value=0)
    S = {c for c in CLS if 0 < ppl[c] < 20}
    out = {}
    if not S:
        for c in CLS:
            out[c] = (round(100 * alle[c] / n), 'shown' if alle[c] else 'zero')
        return out, 0
    T = {c for c in CLS if lr.suppress(alle)[c]}          # what Table 2 hid (allele-based rule, already shared)
    H = S | T
    rest = [c for c in CLS if c not in H]
    if len(H - S) == 1 and all(alle[c] == 0 for c in rest):
        # main class hidden only to protect tiny ones (e.g. TGG): show it as a guaranteed minimum.
        # Each small class holds at most 2 x 19 alleles.
        L = (H - S).pop()
        m = int(np.floor(100 * (n - 38 * len(S)) / n))
        if m <= 0:
            return None, None
        out[L] = (m, 'minimum')
    else:
        while x.loc[x['cls'].isin(H), 'person_id'].nunique() < 20:   # hidden block itself must be >= 20 participants
            cand = [c for c in rest if alle[c] > 0]
            if not cand:
                return None, None
            add = min(cand, key=lambda c: alle[c])
            H.add(add); rest.remove(add)
    for c in rest:
        out[c] = (round(100 * alle[c] / n), 'shown' if alle[c] else 'zero')
    for c in H:
        if c not in out:
            out[c] = (None, 'suppressed' if c in S else 'hidden to protect a small class')
    hatched = 100 - sum(v for v, s in out.values() if v is not None)
    return out, max(hatched, 0)

# ---------------- figure
fig, ax = plt.subplots(figsize=(6.2, 3.6))
xpos, src, xt, xl = 0, [], [], []
for h in ORDER:
    start = xpos
    for anc in ANCS:
        x = d[d['lr_hap'] == h] if anc == 'All' else d[(d['lr_hap'] == h) & (d['ancestry_pred'] == anc.lower())]
        P = x['person_id'].nunique()
        xt.append(xpos); xl.append(anc)
        if P < 20:
            ax.text(xpos, 2, 'n<20', ha='center', fontsize=6, rotation=90)
            src.append({'haplotype': h, 'ancestry': anc, 'participants': '<20', 'class': 'all', 'percent_of_alleles': 'not shown'})
            xpos += 1; continue
        vals, hatched = bar_values(x)
        if vals is None:
            ax.text(xpos, 2, 'not shown', ha='center', fontsize=6, rotation=90)
            src.append({'haplotype': h, 'ancestry': anc, 'participants': P, 'class': 'all', 'percent_of_alleles': 'not shown'})
            xpos += 1; continue
        bottom = 0
        for c in CLS:
            v, st = vals[c]
            src.append({'haplotype': h, 'ancestry': anc, 'participants': P, 'class': c,
                        'percent_of_alleles': {'suppressed': 'suppressed (<20 participants)',
                                               'hidden to protect a small class': 'hidden (protects a small class)',
                                               'minimum': f'>= {v}'}.get(st, v),
                        'status': st})
            if v:
                ax.bar(xpos, v, bottom=bottom, width=0.8, color=CCOL[c], edgecolor='white', lw=0.4)
                if v >= 5:
                    ax.text(xpos, bottom + v / 2, (f'≥{v}' if st == 'minimum' else str(v)), ha='center', va='center',
                            fontsize=6, color='white' if c == 'III' else '#222222')
                bottom += v
        if hatched:
            ax.bar(xpos, hatched, bottom=bottom, width=0.8, color='white', edgecolor='#888888', hatch='////', lw=0.4)
            src.append({'haplotype': h, 'ancestry': anc, 'participants': P, 'class': 'hatched segment',
                        'percent_of_alleles': hatched, 'status': 'suppressed and hidden classes combined (and any slack above a minimum)'})
        xpos += 1
    ax.text((start + xpos - 1) / 2, -17, h, ha='center', fontsize=9, fontweight='bold', color=COL[h])
    xpos += 0.8
ax.set_xticks(xt); ax.set_xticklabels(xl, fontsize=7)
ax.set_ylim(0, 101); ax.set_ylabel('Share of alleles (%)', fontsize=8.5); ax.tick_params(axis='y', labelsize=7.5)
ax.spines[['top', 'right']].set_visible(False)
handles = [Patch(color=CCOL[c], label=c) for c in CLS] + [Patch(facecolor='white', edgecolor='#888888', hatch='////', label='<20, suppressed')]
ax.legend(handles=handles, ncol=5, fontsize=7, frameon=False, loc='lower center', bbox_to_anchor=(0.5, 1.0))
ax.set_title('VNTR class by haplotype and ancestry', fontsize=9.5, fontweight='bold', loc='left', pad=18)
plt.tight_layout()
for ext in ('png', 'pdf', 'svg'):
    plt.savefig(f'ins/results/fig1/fig1e_class_by_haplotype_ancestry.{ext}', dpi=300, bbox_inches='tight')
plt.close(fig)
src = pd.DataFrame(src)
src.to_csv('ins/results/fig1/fig1e_source_data.csv', index=False)
print('saved panel e (png/pdf/svg) and fig1e_source_data.csv')
print('\nPanel e values (percent of alleles):')
print(src.pivot_table(index=['haplotype', 'ancestry'], columns='class', values='percent_of_alleles',
                      aggfunc='first').reindex(columns=CLS + ['hatched segment']).fillna('').to_string())

# ---------------- recheck the Table 2 we already sent, using participants
print('\nCross-check with Table 2: classes Table 2 hid but panel e shows as an exact number')
sent = [('AAT', 'All'), ('AGT', 'All'), ('TGG', 'All'), ('AAT', 'AFR'), ('AAT', 'AMR'), ('AAT', 'EUR'),
        ('AGT', 'AFR'), ('AGT', 'AMR'), ('AGT', 'EUR'), ('AGT', 'MID'), ('TGG', 'AMR'), ('TGG', 'MID')]
flag = []
for h, anc in sent:
    x = d[d['lr_hap'] == h] if anc == 'All' else d[(d['lr_hap'] == h) & (d['ancestry_pred'] == anc.lower())]
    alle = x['cls'].value_counts().reindex(CLS, fill_value=0)
    shown = ~lr.suppress(alle)                        # what the allele-based rule showed in Table 2
    ppl = x.groupby('cls')['person_id'].nunique().reindex(CLS, fill_value=0)
    vals, _ = bar_values(x)
    if vals is None:
        continue
    for c in CLS:
        if (not shown[c]) and vals[c][1] in ('shown',):
            flag.append(f'{h} {anc} class {c}')
print('  none, panel e and Table 2 are consistent' if not flag else '\n'.join('  conflict: ' + f for f in flag))

# ================================================================ AGT class counts
rows = []
for anc in ['All', 'AFR', 'AMR', 'EUR', 'EAS', 'SAS', 'MID']:
    x = d[d['lr_hap'] == 'AGT'] if anc == 'All' else d[(d['lr_hap'] == 'AGT') & (d['ancestry_pred'] == anc.lower())]
    P = x['person_id'].nunique()
    if P < 20:
        rows.append({'ancestry': anc, 'participants': '<20'}); continue
    vals, _ = bar_values(x)                      # same hiding as panel e (and consistent with Table 2)
    if vals is None:
        rows.append({'ancestry': anc, 'participants': P, 'AGT alleles': len(x), 'note': 'classes not shown'}); continue
    alle = x['cls'].value_counts().reindex(CLS, fill_value=0)
    ppl = x.groupby('cls')['person_id'].nunique().reindex(CLS, fill_value=0)
    row = {'ancestry': anc, 'participants': P, 'AGT alleles': len(x)}
    for c in CLS:
        st = vals[c][1]
        if st in ('suppressed', 'hidden to protect a small class'):
            row[f'{c} alleles (participants)'] = '<20' if st == 'suppressed' else 'hidden'
        elif st == 'minimum':
            row[f'{c} alleles (participants)'] = 'hidden'
        else:
            row[f'{c} alleles (participants)'] = f'{alle[c]} ({ppl[c]})'
    rows.append(row)
agt_counts = pd.DataFrame(rows)
if 'AGT alleles' in agt_counts:
    agt_counts['AGT alleles'] = agt_counts['AGT alleles'].astype('Int64')
agt_counts.to_csv('ins/results/fig1/agt_class_counts.csv', index=False)
print('\nAGT class counts, alleles (participants):')
print(agt_counts.to_string(index=False))