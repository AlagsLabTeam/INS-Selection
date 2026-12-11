"""Shared set-up for the INS haplotype scripts (All of Us Researcher Workbench, CDR v9).

Scripts read and write participant-level files under <INS_WORKDIR>/ins/, which never
leave the Workbench. Everything printed, and every table and figure under
ins/results/haplotypes/, is aggregated and suppressed under the All of Us Data and
Statistics Dissemination Policy (no counts below 20, directly or by subtraction).

Allele letters are GRCh38 forward strand. The per-participant file keeps the order
used when it was made, rs689, rs3842753, rs3842752 (TGG, ATA, ATG). Results tables
use the manuscript order rs689, rs3842752, rs3842753 (TGG, AAT, AGT).
"""

import os
import subprocess
from math import sqrt

import pandas as pd

WORKDIR = os.environ.get("INS_WORKDIR", "/home/jupyter")
AUX = os.environ.get("INS_AUX_ROOT", "gs://vwb-aou-datasets-controlled/v9/wgs/short_read/snpindel/aux/")
PHASED_CHR11 = os.environ.get("INS_PHASED_CHR11", AUX + "phasing/chr11.aou.v9.phased.filtered.vcf.bgz")
CONDA_BIN = "/opt/conda/envs/jupyter/bin"

CASES = "ins/cases_analysis_set.tsv"
CONTROLS = "ins/controls_analysis_set.tsv"
SAMPLES = "ins/samples_analysis_set.txt"
GROUPS = "ins/analysis_set_groups.tsv"
VCF = "ins/ins_3snps_phased.vcf.gz"
PERSON = "ins/ins_haplotypes_person.tsv.gz"
RESULTS = "ins/results/haplotypes"

ANC = ["afr", "amr", "eas", "eur", "mid", "sas"]
# position in the per-participant haplotype strings (order rs689, rs3842753, rs3842752)
SNP_IDX = [("rs689", 0, "T"), ("rs3842753", 1, "G"), ("rs3842752", 2, "A")]
SNP_ALLELE = [("rs689", "T", "A"), ("rs3842753", "G", "T"), ("rs3842752", "A", "G")]
SITES = {2160994: ("rs689", "A", "T"), 2159830: ("rs3842753", "T", "G"), 2159843: ("rs3842752", "G", "A")}
REGION = "chr11:2159830,chr11:2159843,chr11:2160994"


def setup():
    """Move to WORKDIR, set the billing project and PATH, refresh the GCS token."""
    os.chdir(WORKDIR)
    proj = os.environ.get("GOOGLE_PROJECT") or subprocess.run(
        "gcloud config get-value project", shell=True, capture_output=True, text=True).stdout.strip()
    os.environ["GOOGLE_PROJECT"] = proj
    os.environ["PATH"] = CONDA_BIN + os.pathsep + os.environ["PATH"]
    refresh_token()
    os.makedirs(RESULTS, exist_ok=True)


def refresh_token():
    """bcftools reads the requester-pays bucket with this token. It lapses after about an hour."""
    os.environ["GCS_OAUTH_TOKEN"] = subprocess.run(
        "gcloud auth print-access-token", shell=True, capture_output=True, text=True).stdout.strip()
    os.environ["GCS_REQUESTER_PAYS_PROJECT"] = os.environ.get("GOOGLE_PROJECT", "")


def sh(cmd):
    r = subprocess.run(cmd, shell=True, executable="/bin/bash", capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"FAILED (exit {r.returncode}): {cmd}\n{r.stderr}")
    return r.stdout.strip()


def read_aux(name, **kw):
    path = AUX + name
    if path.startswith("gs://"):
        kw["storage_options"] = {"requester_pays": True, "project": os.environ["GOOGLE_PROJECT"]}
    return pd.read_csv(path, **kw)


def mask(n):
    """A count as printed: '<20' for 1 to 19."""
    n = int(n)
    return "<20" if 0 < n < 20 else n


def funnel(steps):
    """Print a chain of counts (each a subset of the one before) so no step can be
    subtracted from a neighbour to reveal 1 to 19 people. The last count is always
    shown. Working backwards, an earlier count is shown only if it differs from the
    next shown count by 0 or at least 20."""
    shown, nxt = {}, None
    for label, n in reversed(steps):
        if nxt is None or (n - nxt) == 0 or (n - nxt) >= 20:
            shown[label], nxt = n, n
        else:
            shown[label] = "not shown"
    return " | ".join(f"{label} {shown[label]}" for label, _ in steps)


def to_manuscript(h):
    """rs689-rs3842753-rs3842752 (ATA) -> rs689-rs3842752-rs3842753 (AAT)."""
    return h[0] + h[2] + h[1] if len(h) == 3 else h


def wilson(k, n, z=1.96):
    """95% Wilson score interval for k of n."""
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


def safe_hide(counts):
    """Cells to hide: every count from 1 to 19, plus extra cells (smallest shown first)
    until no hidden cell can be recovered by subtracting the shown cells from the total."""
    hidden = {k for k, v in counts.items() if 0 < v < 20}
    while hidden and (len(hidden) == 1 or sum(counts[k] for k in hidden) < 20):
        shown = [k for k, v in counts.items() if k not in hidden and v > 0]
        if not shown:
            break
        hidden.add(min(shown, key=lambda k: counts[k]))
    return hidden


def hudson_fst(p1, n1, p2, n2):
    """Hudson F_ST for one biallelic marker (allele frequencies p1, p2 on n1, n2 chromosomes)."""
    num = (p1 - p2) ** 2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
    den = p1 * (1 - p2) + p2 * (1 - p1)
    return num / den if den > 0 else float("nan")


def read_person():
    return pd.read_csv(PERSON, sep="\t", dtype=str)


def save(df, name):
    path = os.path.join(RESULTS, name)
    df.to_csv(path, sep="\t", index=False)
    return path
