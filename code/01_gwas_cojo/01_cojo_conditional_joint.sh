#!/usr/bin/env bash
# Description
#   GCTA-COJO per trait against the All of Us European LD reference (--diff-freq 0.2):
#     conditional:  rs3842752 | rs3842753  and  rs3842753 | rs3842752
#     joint:        rs3842753 + rs3842752
#     sensitivity:  rs3842752 | rs689,  rs689 | rs3842752,  joint rs689 + rs3842752
#   Stepwise selection (--cojo-slct) is also run for T1D, T2D and IGF-1 (not reported).
#
# Inputs
#   ~/cojo/cojo_prep/{trait}.ma                harmonised GWAS summary statistics
#   ~/cojo/ldref/ref_ins.{bed,bim,fam,afreq}   LD reference
#
# Outputs
#   ~/cojo/out/{trait}.{cond753,cond752,cond689}.cma.cojo
#   ~/cojo/out/{trait}.{joint,joint689}.jma.cojo
#   ~/cojo/out/cojo_results_tidy.csv           marginal, conditional and joint estimates, all traits
set -uo pipefail
export PATH="$HOME/bin:$PATH"
REF=~/cojo/ldref/ref_ins; MA=~/cojo/cojo_prep; O=~/cojo/out
mkdir -p $O && cd $O
K753=chr11:2159830:T:G; K752=chr11:2159843:G:A; K689=chr11:2160994:A:T
echo $K753 > cond753.txt; echo $K752 > cond752.txt; echo $K689 > cond689.txt
printf "%s\n" $K753 $K752 > joint753_752.txt; printf "%s\n" $K689 $K752 > joint689_752.txt
G="gcta64 --bfile $REF --diff-freq 0.2 --thread-num 4"
for T in T1D LADA T1DAAO T2D HbA1c Glucose IGF1 RGadjFT FGadjBMI HbA1c_MAGIC; do
  $G --cojo-file $MA/$T.ma --cojo-cond cond753.txt --out $T.cond753 > /dev/null 2>&1
  $G --cojo-file $MA/$T.ma --cojo-cond cond752.txt --out $T.cond752 > /dev/null 2>&1
  $G --cojo-file $MA/$T.ma --extract joint753_752.txt --cojo-joint --out $T.joint > /dev/null 2>&1
  # sensitivity: rs689 in place of rs3842753
  $G --cojo-file $MA/$T.ma --cojo-cond cond689.txt --out $T.cond689 > /dev/null 2>&1
  $G --cojo-file $MA/$T.ma --extract joint689_752.txt --cojo-joint --out $T.joint689 > /dev/null 2>&1
  case $T in T1D|T2D|IGF1)
    $G --cojo-file $MA/$T.ma --cojo-slct --cojo-p 5e-8 --cojo-wind 1000 --out $T.slct > /dev/null 2>&1 ;;
  esac
done
plink --bfile $REF --extract <(printf "%s\n" $K753 $K752 $K689) --r2 square --out key_r2 > /dev/null 2>&1

python3 - <<'PY'
import csv, math, os, re
K = {'chr11:2159830:T:G': ('rs3842753', 'G'), 'chr11:2159843:G:A': ('rs3842752', 'A'), 'chr11:2160994:A:T': ('rs689', 'T')}
BIN = {'T1D', 'LADA', 'T2D'}
TRAITS = ['T1D', 'LADA', 'T1DAAO', 'T2D', 'HbA1c', 'Glucose', 'IGF1', 'RGadjFT', 'FGadjBMI', 'HbA1c_MAGIC']
ids = [l.split()[1] for l in open(os.path.expanduser('~/cojo/ldref/ref_ins.bim')) if l.split()[1] in K]
r2 = {}
if os.path.exists('key_r2.ld'):
    M = [l.split() for l in open('key_r2.ld')]
    for i, a in enumerate(ids):
        for j, b in enumerate(ids): r2[(a, b)] = float(M[i][j])
R2_753_752 = r2.get(('chr11:2159830:T:G', 'chr11:2159843:G:A'), float('nan'))
R2_689_752 = r2.get(('chr11:2160994:A:T', 'chr11:2159843:G:A'), float('nan'))
reff = {}
for l in open(os.path.expanduser('~/cojo/ldref/ref_ins.afreq')):
    p = l.split()
    if p[1] in K: reff[p[1]] = (p[3], float(p[5]))   # ALT, ALT_FREQS

def read(path):
    if not os.path.exists(path): return {}
    with open(path) as f:
        r = csv.DictReader(f, delimiter='\t')
        return {row['SNP']: row for row in r}

def emit(rows, T, snp, model, ea, b, se, p, n, freq_gwas, other=''):
    name, want = K[snp]
    b, se = float(b), float(se)
    if ea != want: b = -b; freq_gwas = 1 - freq_gwas if freq_gwas is not None else None
    fr = reff.get(snp); fref = (fr[1] if fr[0] == want else 1 - fr[1]) if fr else None
    row = dict(trait=T, variant=name, snp_id=snp, model=model, conditioned_on=other, effect_allele=want,
               b=f'{b:.6g}', se=f'{se:.6g}', p=p, n=n,
               freq_gwas='' if freq_gwas is None else f'{freq_gwas:.4f}', freq_ref='' if fref is None else f'{fref:.4f}',
               OR='', OR_lo='', OR_hi='', r2_753_752=f'{R2_753_752:.4f}', r2_689_752=f'{R2_689_752:.4f}')
    if T in BIN:
        row.update(OR=f'{math.exp(b):.4f}', OR_lo=f'{math.exp(b-1.96*se):.4f}', OR_hi=f'{math.exp(b+1.96*se):.4f}')
    rows.append(row)

rows = []
for T in TRAITS:
    ma = {}
    for l in open(os.path.expanduser(f'~/cojo/cojo_prep/{T}.ma')):
        p = l.split()
        if p[0] in K: ma[p[0]] = p
    for snp in K:
        if snp in ma:
            _, a1, a2, fq, b, se, p, n = ma[snp]
            emit(rows, T, snp, 'marginal', a1, b, se, p, n, float(fq))
    for tag, other, snp in [('cond753', 'rs3842753', 'chr11:2159843:G:A'), ('cond752', 'rs3842752', 'chr11:2159830:T:G'),
                            ('cond689', 'rs689', 'chr11:2159843:G:A'), ('cond752', 'rs3842752', 'chr11:2160994:A:T')]:
        r = read(f'{T}.{tag}.cma.cojo').get(snp)
        if r: emit(rows, T, snp, 'conditional' if 'rs689' not in (other, K[snp][0]) else 'conditional_sens_rs689', r['refA'], r['bC'], r['bC_se'], r['pC'], r['n'], float(r['freq']), other)
    for tag, model in [('joint', 'joint'), ('joint689', 'joint_sens_rs689')]:
        for snp, r in read(f'{T}.{tag}.jma.cojo').items():
            if snp in K: emit(rows, T, snp, model, r['refA'], r['bJ'], r['bJ_se'], r['pJ'], r['n'], float(r['freq']))
cols = list(rows[0].keys())
with open('cojo_results_tidy.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(rows)
# per-trait run diagnostics from logs
with open('cojo_run_diagnostics.txt', 'w') as f:
    for T in TRAITS:
        for tag in ['cond753', 'cond752', 'joint', 'cond689', 'joint689', 'slct']:
            lg = f'{T}.{tag}.log'
            if not os.path.exists(lg): continue
            txt = open(lg).read()
            keep = [l for l in txt.splitlines() if re.search(r'matched|SNPs are included|allele frequency|Error|error|collinear|phenotypic variance|SNP\(s\) have been|selected|excluded|freq', l)]
            f.write(f'## {lg}\n' + '\n'.join(keep[:15]) + '\n')
        s = read(f'{T}.slct.jma.cojo')
        if s: f.write(f'## {T} stepwise selected: ' + ', '.join(f"{k}(pJ={v['pJ']})" for k, v in s.items()) + '\n')
PY
