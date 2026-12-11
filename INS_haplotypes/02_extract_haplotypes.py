"""02. Extract rs689, rs3842752 and rs3842753 from the All of Us phased release and decode haplotypes.

Reads the three sites for the analysis set straight from the requester-pays phased
chr11 VCF (Beagle 5.5, aux/phasing/), checks REF/ALT and that every genotype is
phased and present, and writes each participant's two haplotypes.

Writes ins/samples_analysis_set.txt, ins/analysis_set_groups.tsv,
ins/ins_3snps_phased.vcf.gz and ins/ins_haplotypes_person.tsv.gz (participant-level).
Haplotype letters in that file are in the order rs689, rs3842753, rs3842752.
Expected: 3 records, 357,933 samples, all phased, none missing, 715,866 chromosomes.
"""

import pandas as pd

import common

common.setup()

cases = pd.read_csv(common.CASES, sep="\t", dtype=str).assign(group="case")
ctrls = pd.read_csv(common.CONTROLS, sep="\t", dtype=str).assign(group="control")
aset = pd.concat([cases, ctrls], ignore_index=True)
assert aset["person_id"].is_unique
aset[["person_id"]].to_csv(common.SAMPLES, index=False, header=False)
aset.to_csv(common.GROUPS, sep="\t", index=False)
print("analysis set:", len(aset))

common.sh(f"bcftools view -r {common.REGION} -S {common.SAMPLES} -Oz -o {common.VCF} {common.PHASED_CHR11}")
common.sh(f"bcftools index -t -f {common.VCF}")
print("records:", common.sh(f"bcftools index -n {common.VCF}"))
samples = common.sh(f"bcftools query -l {common.VCF}").split("\n")
print("samples:", len(samples))

gts = {}
for ln in common.sh(f"bcftools query -f '%POS\\t%REF\\t%ALT[\\t%GT]\\n' {common.VCF}").split("\n"):
    f = ln.split("\t")
    pos, ref, alt, g = int(f[0]), f[1], f[2], f[3:]
    name, eref, ealt = common.SITES[pos]
    assert (ref, alt) == (eref, ealt), (pos, ref, alt)
    assert len(g) == len(samples)
    n_phased = sum("|" in x for x in g)
    n_bad = sum(x not in ("0|0", "0|1", "1|0", "1|1") for x in g)
    print(f"{name:10s} {pos}  {ref}>{alt}  phased {n_phased}  other or missing {common.mask(n_bad)}")
    gts[name] = g

ORDER = ["rs689", "rs3842753", "rs3842752"]
LET = {name: (ref, alt) for name, ref, alt in common.SITES.values()}
hap = {1: [""] * len(samples), 2: [""] * len(samples)}
for name in ORDER:
    ref, alt = LET[name]
    for i, x in enumerate(gts[name]):
        a1, a2 = x.split("|")
        hap[1][i] += ref if a1 == "0" else alt
        hap[2][i] += ref if a2 == "0" else alt

per = pd.DataFrame({"person_id": samples, "hap1": hap[1], "hap2": hap[2]})
per = per.merge(aset, on="person_id", how="left", validate="1:1")
assert per["ancestry_pred"].notna().all()
per.to_csv(common.PERSON, sep="\t", index=False)

# pooled haplotype counts, all ancestry groups, manuscript order, suppressed
allh = pd.concat([per["hap1"], per["hap2"]]).map(common.to_manuscript).value_counts()
hid = common.safe_hide(allh.to_dict())
print(f"\nchromosomes: {allh.sum()}  (haplotypes in the order rs689, rs3842752, rs3842753)")
for h, v in allh.items():
    print(f"  {h}  " + ("hidden" if h in hid else f"{v}  {v / allh.sum():.4f}"))
