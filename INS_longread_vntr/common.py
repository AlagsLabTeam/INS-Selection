"""Shared set-up for the INS VNTR long-read scripts.

Runs inside the All of Us Researcher Workbench (Controlled Tier, CDR v9). The scripts
read and write participant-level files under <INS_WORKDIR>/ins/, which never leave the
Workbench. Everything they print or save under ins/results/ is aggregated and
suppressed under the All of Us Data and Statistics Dissemination Policy (no counts
below 20, directly or by subtraction).

Haplotypes are named by the GRCh38 forward-strand alleles at rs689, rs3842752 and
rs3842753, in that order: TGG (T1D risk), AAT (protective), AGT.
"""

import hashlib
import os
import subprocess
import sys

import numpy as np
import pandas as pd

WORKDIR = os.environ.get("INS_WORKDIR", "/home/jupyter")
LR_ROOT = os.environ.get("INS_LR_ROOT", "gs://vwb-aou-datasets-controlled/v9/wgs/long_read/")
CONDA_BIN = "/opt/conda/envs/jupyter/bin"

# All paths below are relative to WORKDIR
HAPLOTYPES = "ins/ins_haplotypes_person.tsv.gz"     # from the All of Us haplotype analysis
PEOPLE = "ins/lr_people.tsv"                        # 01 writes, 02 to 07 read
ALLELES = "ins/lr_all_alleles.tsv"                  # 02 writes (plus ins/lr_all_alleles_reads.tsv)
ALLELES_V2 = "ins/lr_all_alleles_v2.tsv"            # 03 writes
ANALYSIS_SET = "ins/lr_all_alleles_v2_analysis.tsv" # 03 writes, 04 to 07 read
RESULTS = "ins/results"

MODULE_MD5 = "2863e938910ef9ada548f57a96a3e5a3"     # tested version of ins_vntr_longread.py
HAPS = ["TGG", "AGT", "AAT"]
CLASSES = ["I", "II", "III", "other"]
MAIN_PAIRS = ["TGG/TGG", "AGT/TGG", "AAT/TGG", "AAT/AGT", "AGT/AGT", "AAT/AAT"]


def setup():
    """Move to WORKDIR, set the billing project and PATH, import and check the module.
    Returns the module. Stops if the module is not the tested version, unless
    INS_ALLOW_UNVERIFIED_MODULE=1 is set (for tests on simulated data only)."""
    os.chdir(WORKDIR)
    proj = os.environ.get("GOOGLE_PROJECT") or subprocess.run(
        "gcloud config get-value project", shell=True, capture_output=True, text=True).stdout.strip()
    os.environ["GOOGLE_PROJECT"] = proj
    os.environ["PATH"] = CONDA_BIN + os.pathsep + os.environ["PATH"]
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path:
        sys.path.insert(0, here)
    import ins_vntr_longread as lr
    md5 = hashlib.md5(open(lr.__file__, "rb").read()).hexdigest()
    if md5 != MODULE_MD5 and os.environ.get("INS_ALLOW_UNVERIFIED_MODULE") != "1":
        sys.exit(f"ins_vntr_longread.py is not the tested version (md5 {md5}). Stopping.")
    return lr


def read_lr(name, **kw):
    """Read a file from the long-read release (requester pays on GCS)."""
    path = LR_ROOT + name
    if path.startswith("gs://"):
        kw["storage_options"] = {"requester_pays": True, "project": os.environ["GOOGLE_PROJECT"]}
    return pd.read_csv(path, **kw)


def k20(v):
    """A count as printed: '<20' for 1 to 19, otherwise the number."""
    return "<20" if 0 < v < 20 else int(v)


def reorder_haplotypes(df):
    """The October haplotype file uses the order rs689, rs3842753, rs3842752 (ATA, ATG).
    Swap the last two letters to the manuscript order rs689, rs3842752, rs3842753
    (AAT, AGT) and add the unordered pair. Check: TGG 0.2621 in AFR, AAT 0.2138 in
    EUR and AGT 0.6348 in AFR, as in the haplotype analysis."""
    swap = lambda h: h[0] + h[2] + h[1]
    out = df.copy()
    out["h1"], out["h2"] = out["hap1"].map(swap), out["hap2"].map(swap)
    out["hap_pair"] = ["/".join(sorted(p)) for p in zip(out["h1"], out["h2"])]
    return out


def assign_class(repeats):
    """Conventional VNTR classes, applied only after measurement:
    I 26-63, II 64-140, III 141-209 repeats (rounded), other outside these."""
    r = pd.Series(repeats).round()
    return pd.Series(np.select([r.between(26, 63), r.between(64, 140), r.between(141, 209)],
                               ["I", "II", "III"], "other"), index=r.index)


def read_people():
    return pd.read_csv(PEOPLE, sep="\t", dtype={"person_id": str})


def read_analysis_set():
    return pd.read_csv(ANALYSIS_SET, sep="\t", dtype={"person_id": str})


def call_status(lr, alleles_v2, people):
    """One row per participant: short-read pair, ancestry, platform, whether both
    alleles were called, the long-read pair, and whether the participant is usable
    (both alleles called and the long-read pair matches the short-read pair)."""
    ok = alleles_v2[alleles_v2["allele"] > 0]
    pair = lr.lr_hap_pair(ok).rename("lr_pair")
    per = alleles_v2.groupby("person_id").agg(
        sr_hap_pair=("sr_hap_pair", "first"), anc=("ancestry_pred", "first"),
        ok=("allele", lambda a: (a > 0).sum() == 2))
    per = per.join(pair).join(people.set_index("person_id")["platform"])
    per["agree"] = per["lr_pair"] == per["sr_hap_pair"]
    per["usable"] = per["ok"] & per["agree"]
    return per


def save_table(df, name):
    """Save a suppressed results table under ins/results/tables/."""
    os.makedirs(os.path.join(RESULTS, "tables"), exist_ok=True)
    path = os.path.join(RESULTS, "tables", name)
    df.to_csv(path, sep="\t", index=False)
    return path
