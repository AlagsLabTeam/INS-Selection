"""07. Repeat-unit composition of a sample of alleles.

Up to 40 alleles per comparison group (random, seed 7), plus every allele above 230
repeats. For each allele, the read closest to the called length (same haplotype) is
taken, and the VNTR sequence is tiled with the 14-bp unit (ACCCCTGTCCCCAC, any
phase, up to 3 mismatches per unit).

A. Repeat purity: share of the allele made of the unit, non-repeat stretches, and
   mismatches per unit.
B. Similarity in the order of unit variants between alleles (median pairwise
   SequenceMatcher ratio, 1 = identical), within and between groups.

The per-allele sequences are kept in memory only and are not saved.
Saves the two summary tables to ins/results/tables/.
"""

import os
from collections import Counter
from difflib import SequenceMatcher

import numpy as np
import pandas as pd
import pysam

import common

lr = common.setup()
os.makedirs('lr_tmp', exist_ok=True)


MOTIF = 'ACCCCTGTCCCCAC'          # TRGT motif, forward strand
ROT = [MOTIF[k:] + MOTIF[:k] for k in range(14)]

def vntr_seq(read):
    """(haplotype or None, VNTR sequence or None) for one read, same anchors as lr.read_measure."""
    hap, L = lr.read_measure(read)
    if L is None:
        return hap, None
    ref2q = {r: q for q, r in read.get_aligned_pairs(matches_only=True)}
    rl, ql = lr._anchor(ref2q, lr.VNTR_START - 2, -1)
    rr, qr = lr._anchor(ref2q, lr.VNTR_END, +1)
    s = read.query_sequence[ql + 1:qr]
    le, rgt = (lr.VNTR_START - 2) - rl, rr - lr.VNTR_END
    s = s[le:len(s) - rgt] if rgt else s[le:]
    return hap, s

def _mm(a, b):
    return sum(x != y for x, y in zip(a, b))

def tile(seq, maxmm=3):
    """Walk along the sequence. Where the next 14 bp are within maxmm mismatches of the
    repeat unit (any phase), count one unit and jump 14 bp. Otherwise count 1 bp as
    non-repeat. Returns canonical units (rotated back to MOTIF phase) and the lengths of
    non-repeat stretches."""
    i, units, gaps, g = 0, [], [], 0
    while i <= len(seq) - 14:
        w = seq[i:i + 14]
        d = [_mm(w, r) for r in ROT]
        k = min(range(14), key=d.__getitem__)
        if d[k] <= maxmm:
            if g:
                gaps.append(g); g = 0
            units.append(w[14 - k:] + w[:14 - k] if k else w)
            i += 14
        else:
            g += 1; i += 1
    g += len(seq) - i
    if g:
        gaps.append(g)
    return units, gaps

def allele_metrics(seq):
    units, gaps = tile(seq)
    return {'len_bp': len(seq), 'n_units': len(units),
            'purity': 14 * len(units) / max(len(seq), 1),
            'longest_nonrepeat_bp': max(gaps) if gaps else 0,
            'mean_mm_per_unit': (sum(_mm(u, MOTIF) for u in units) / len(units)) if units else None,
            'units': units}

def unit_codes(units_list, top=60):
    """Map each unit variant to one letter (most common variants first, rare ones to '?')."""
    c = Counter(u for units in units_list for u in units)
    code = {u: chr(65 + i) if i < 26 else chr(97 + i - 26) for i, (u, _) in enumerate(c.most_common(min(top, 52)))}
    return [''.join(code.get(u, '?') for u in units) for units in units_list], c

def similarity(a, b):
    return SequenceMatcher(None, a, b, autojunk=False).ratio()

def k20(v): return '<20' if 0 < v < 20 else int(v)
okk2 = common.read_analysis_set()

# 1. which alleles to check: one row per distinct allele, sorted into comparison groups
a = okk2.drop_duplicates(['person_id', 'lr_hap', 'vntr_bp']).copy()
r = a['repeats']
a['group'] = np.select(
    [r > 230,
     (a['lr_hap'] == 'TGG') & r.between(26, 63.5),
     (a['lr_hap'] == 'AGT') & r.between(26, 63.5),
     (a['lr_hap'] == 'AGT') & r.between(78, 94),
     (a['lr_hap'] == 'AGT') & r.between(63.5, 140.5),
     (a['lr_hap'] == 'AGT') & r.between(140.5, 209.5),
     (a['lr_hap'] == 'AAT') & r.between(140.5, 209.5)],
    ['very long (>230)', 'TGG class I', 'AGT class I', 'AGT ~86', 'AGT other II', 'AGT class III', 'AAT class III'], 'none')
a = a[a['group'] != 'none']
pick = pd.concat([gg if g == 'very long (>230)' else gg.sample(min(len(gg), 40), random_state=7)
                  for g, gg in a.groupby('group')])
uri = common.read_people().set_index('person_id')['bam_uri']

# 2. fetch each person's reads once, keep the read closest to each called allele length
rows, problems = [], 0
lr.refresh_token()
for i, (pid, targets) in enumerate(pick.groupby('person_id')):
    if i and i % 40 == 0:
        lr.refresh_token()
    local = f'lr_tmp/seq_{pid}.bam'
    try:
        lr.fetch_region(uri[pid], local)
        with pysam.AlignmentFile(local) as bam:
            reads = [vntr_seq(rd) for rd in bam.fetch('chr11', lr.VNTR_START - 1, lr.VNTR_END)]
        reads = [(h, s) for h, s in reads if s]
        for _, t in targets.iterrows():
            tol = max(28, 0.03 * t['vntr_bp'])
            m = [s for h, s in reads if h == t['lr_hap'] and abs(len(s) - t['vntr_bp']) <= tol]
            if not m:
                continue
            s = min(m, key=lambda s: abs(len(s) - t['vntr_bp']))
            met = allele_metrics(s)
            rows.append({'person_id': pid, 'group': t['group'], 'ancestry_pred': t['ancestry_pred'],
                         'lr_hap': t['lr_hap'], 'vntr_bp': t['vntr_bp'], 'n_matching_reads': len(m),
                         'seq': s, **{k: v for k, v in met.items() if k != 'units'}})
    except Exception:
        problems += 1
    finally:
        for f in (local, local + '.bai'):
            if os.path.exists(f):
                os.remove(f)
seqchk = pd.DataFrame(rows)
print('alleles with a sequence:', len(seqchk), '| people with a fetch problem:', k20(problems))

order = ['TGG class I', 'AGT class I', 'AGT ~86', 'AGT other II', 'AGT class III', 'AAT class III', 'very long (>230)']
seqchk['units'] = seqchk['seq'].apply(lambda s: tile(s)[0])
seqchk['code'], _ = unit_codes(seqchk['units'].tolist())

print('A. Is each allele made of the 14 bp repeat unit?')
out = []
for g in order:
    x = seqchk[seqchk['group'] == g]
    n = x['person_id'].nunique()
    if n < 20:
        out.append({'group': g, 'alleles': k20(len(x))}); continue
    out.append({'group': g, 'alleles': len(x),
                'median repeat purity': round(x['purity'].median(), 3),
                'share purity >= 0.95': round((x['purity'] >= 0.95).mean(), 3),
                'share with >= 50 bp non-repeat': round((x['longest_nonrepeat_bp'] >= 50).mean(), 3),
                'median mismatches per unit': round(x['mean_mm_per_unit'].median(), 2)})
A = pd.DataFrame(out)
print(A.to_string(index=False))

print('\nB. How similar are alleles in their order of repeat-unit variants? (1 = identical, median of pairs)')
big = [g for g in order if seqchk.loc[seqchk['group'] == g, 'person_id'].nunique() >= 20 and g != 'very long (>230)']
codes = {g: seqchk.loc[seqchk['group'] == g, 'code'].tolist() for g in big}
mat = pd.DataFrame(index=big, columns=big, dtype=float)
for g1 in big:
    for g2 in big:
        if g1 == g2:
            c = codes[g1]
            sims = [similarity(c[i], c[j]) for i in range(len(c)) for j in range(i + 1, len(c))]
        else:
            sims = [similarity(p, q) for p in codes[g1] for q in codes[g2]]
        mat.loc[g1, g2] = round(float(np.median(sims)), 3)
print(mat.to_string())

common.save_table(A, 'repeat_purity.tsv')
common.save_table(mat.reset_index().rename(columns={'index': 'group'}), 'repeat_unit_order_similarity.tsv')
print('\nsaved: repeat_purity.tsv and repeat_unit_order_similarity.tsv under', common.RESULTS + '/tables/')