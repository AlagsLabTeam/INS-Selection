"""01. The analysis set: T1D cases and diabetes-free controls with short-read WGS.

Inputs are the two cohorts exported from the All of Us Cohort Builder (CDR C2025Q4R6):
  cases:    T1D diagnosis code, insulin, and no sustained oral antihyperglycaemic use
  controls: no T1D, T2D, gestational or unspecified diabetes
Each export needs a person_id column. Pass their paths (local or gs://):

    python 01_build_analysis_set.py --cases <cases export> --controls <controls export>

Keeps participants with short-read WGS (present in the ancestry file), removes those
flagged by All of Us sample QC (aux/qc/flagged_samples.tsv) and those outside the
maximal unrelated set (aux/relatedness/relatedness_flagged_samples.tsv; Hail pc_relate,
kinship > 0.1), and keeps the six labelled genetic ancestry groups.

Writes ins/cases_analysis_set.tsv and ins/controls_analysis_set.tsv (participant-level).
Expected: 724 cases and 357,209 controls (357,933 in all).
"""

import argparse
import os

import pandas as pd

import common

ap = argparse.ArgumentParser()
ap.add_argument("--cases", required=True)
ap.add_argument("--controls", required=True)
args = ap.parse_args()
# resolve local paths before setup() moves to the working folder
for k in ("cases", "controls"):
    p = getattr(args, k)
    if not p.startswith("gs://"):
        setattr(args, k, os.path.abspath(p))

common.setup()


def read_ids(path):
    df = pd.read_csv(path, sep=None, engine="python", usecols=["person_id"], dtype=str)
    return set(df["person_id"])


cases, ctrls = read_ids(args.cases), read_ids(args.controls)
print("cohort exports: cases", len(cases), "| controls", len(ctrls),
      "| in both:", common.mask(len(cases & ctrls)))

anc = common.read_aux("ancestry/ancestry_preds.tsv", sep="\t", usecols=["research_id", "ancestry_pred"],
                      dtype={"research_id": str})
anc = anc.set_index("research_id")["ancestry_pred"]
qc = set(common.read_aux("qc/flagged_samples.tsv", sep="\t", usecols=["s"], dtype=str)["s"])
rel = set(common.read_aux("relatedness/relatedness_flagged_samples.tsv", sep="\t",
                          usecols=["sample_id"], dtype=str)["sample_id"])
print("short-read WGS participants:", len(anc), "| QC-flagged:", len(qc), "| relatedness-flagged:", len(rel))

out = {}
for label, ids, path in [("cases", cases, common.CASES), ("controls", ctrls, common.CONTROLS)]:
    wgs = ids & set(anc.index)
    kept = wgs - qc - rel
    a = anc.loc[sorted(kept)]
    a = a[a.isin(common.ANC)]
    print(f"\n{label}: " + common.funnel([("exported", len(ids)), ("with WGS", len(wgs)),
                                          ("after QC and relatedness", len(kept)),
                                          ("in the six ancestry groups", len(a))]))
    by = a.value_counts().reindex(common.ANC, fill_value=0).to_dict()
    hid = common.safe_hide(by)
    print("  by ancestry:", {k: (("<20" if 0 < v < 20 else "hidden") if k in hid else v) for k, v in by.items()})
    out[label] = a.rename_axis("person_id").reset_index()
    out[label].to_csv(path, sep="\t", index=False)

print("\nanalysis set:", len(out["cases"]) + len(out["controls"]), "participants")
