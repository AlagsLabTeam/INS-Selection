"""
INS VNTR, long-read arm: per-allele repeat length phased to the SNP haplotype.

Every allele is measured from single long reads that span the three SNPs AND the
VNTR, so the SNP letters and the repeat length come from the same molecule.
No separate phasing step is needed.

GRCh38, 1-based. Forward-strand letters. Haplotype order rs689-rs3842752-rs3842753.
"""

import os
import subprocess
from collections import defaultdict

import numpy as np
import pandas as pd
import pysam

VNTR_START, VNTR_END = 2161570, 2161976          # 1-based, inclusive
VNTR_REF_LEN = VNTR_END - VNTR_START + 1           # 407
UNIT = 14
SNPS = {"rs689": 2160994, "rs3842752": 2159843, "rs3842753": 2159830}
HAP_ORDER = ["rs689", "rs3842752", "rs3842753"]
VALID = {"rs689": "AT", "rs3842752": "GA", "rs3842753": "TG"}
REGION = "chr11:2159700-2162200"
ANCHOR_SEARCH = 60
PACBIO = {"revio", "sequel2", "sequel2e"}
# a one-haplotype person whose reads disagree by more than this, and cannot be split, gets no call
UNCERTAIN_REPEATS = 20
UNCERTAIN_FRAC = 0.30
# fixed column order for the output file, so failed and successful rows line up
OUT_COLS = ["person_id", "ancestry_pred", "sr_hap_pair", "allele", "lr_hap", "vntr_bp",
            "repeats", "n_reads", "sd_bp", "n_spanning", "n_spanning_no_hap",
            "n_haps_seen", "n_alleles", "error"]
READ_COLS = ["person_id", "lr_hap", "vntr_bp"]


def refresh_token():
    tok = subprocess.run("gcloud auth print-access-token", shell=True,
                         capture_output=True, text=True).stdout.strip()
    os.environ["GCS_OAUTH_TOKEN"] = tok
    os.environ["GCS_REQUESTER_PAYS_PROJECT"] = os.environ.get("GOOGLE_PROJECT", "")


def fetch_region(bam_uri, out_bam):
    """Copy the INS region of a remote BAM to a small local BAM (+ index)."""
    r = subprocess.run(["samtools", "view", "-b", "-o", out_bam, bam_uri, REGION],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(r.stderr.strip()[:300])
    pysam.index(out_bam)
    return out_bam


def _anchor(ref2q, pos0, step):
    """Nearest reference position (0-based) from pos0 outward with a matched base."""
    for k in range(ANCHOR_SEARCH + 1):
        p = pos0 + step * k
        if p in ref2q:
            return p, ref2q[p]
    return None, None


def read_measure(read):
    """Return (haplotype string or None, VNTR length in bp or None) for one read."""
    if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
        return None, None
    pairs = read.get_aligned_pairs(matches_only=True)
    ref2q = {r: q for q, r in pairs}
    seq = read.query_sequence
    letters = []
    for snp in HAP_ORDER:
        q = ref2q.get(SNPS[snp] - 1)
        b = seq[q] if q is not None else None
        letters.append(b if (b is not None and b in VALID[snp]) else None)
    hap = "".join(letters) if all(letters) else None

    rl, ql = _anchor(ref2q, VNTR_START - 2, -1)
    rr, qr = _anchor(ref2q, VNTR_END, +1)
    if rl is None or rr is None:
        return hap, None
    extra = (qr - ql) - (rr - rl)
    return hap, VNTR_REF_LEN + extra


def _split_by_gap(lengths, min_reads=2):
    """Split one haplotype's read lengths into two alleles if there is a clear gap."""
    x = np.sort(np.asarray(lengths))
    if len(x) < 2 * min_reads:
        return [x]
    gaps = np.diff(x)
    i = int(np.argmax(gaps))
    left, right = x[: i + 1], x[i + 1:]
    big = gaps[i] > max(2 * UNIT, 0.05 * np.median(x))
    if big and len(left) >= min_reads and len(right) >= min_reads:
        return [left, right]
    return [x]


def collect_reads(local_bam):
    """(haplotype or None, VNTR length in bp) for every read that spans the VNTR."""
    out = []
    with pysam.AlignmentFile(local_bam) as bam:
        for read in bam.fetch("chr11", VNTR_START - 1, VNTR_END):
            hap, L = read_measure(read)
            if L is not None:
                out.append((hap, L))
    return out


def call_alleles(reads, min_reads=2, expected=None):
    """Per-allele calls from one person's spanning reads.
    Two haplotypes seen: one allele each (median length of its reads).
    One haplotype: split into two alleles if there is a clear gap with >= min_reads
    each side. If not, and the reads disagree by more than UNCERTAIN_REPEATS repeats
    AND more than UNCERTAIN_FRAC of the shorter length, the person is uncertain
    (no call). Otherwise both copies get the median length."""
    by_hap = defaultdict(list)
    n_nohap = 0
    for hap, L in reads:
        if hap is None:
            n_nohap += 1
        else:
            by_hap[hap].append(L)
    groups = {h: v for h, v in by_hap.items() if len(v) >= min_reads}
    # heterozygous by short reads: accept a single read for a haplotype in that pair.
    # The read's own SNP letters still name the haplotype. Long alleles get fewer
    # spanning reads, so without this they drop out more often than short ones.
    if isinstance(expected, str) and "/" in expected:
        e = expected.split("/")
        if e[0] != e[1]:
            for hh in e:
                if hh not in groups and len(by_hap.get(hh, [])) >= 1:
                    groups[hh] = by_hap[hh]
    alleles = []
    if len(groups) >= 2:
        top = sorted(groups.items(), key=lambda kv: -len(kv[1]))[:2]
        for h, v in top:
            alleles.append((h, float(np.median(v)), len(v), float(np.std(v))))
    elif len(groups) == 1:
        h, v = next(iter(groups.items()))
        parts = _split_by_gap(v, min_reads)
        if len(parts) == 2:
            for p in parts:
                alleles.append((h, float(np.median(p)), len(p), float(np.std(p))))
        else:
            xs = np.sort(np.asarray(v, dtype=float))
            gaps = np.diff(xs)
            i = int(np.argmax(gaps))
            if gaps[i] > UNCERTAIN_REPEATS * UNIT and gaps[i] > UNCERTAIN_FRAC * xs[i]:
                raise ValueError("uncertain: reads on one haplotype disagree, too few to split")
            m = float(np.median(v))
            alleles += [(h, m, len(v), float(np.std(v))), (h, m, len(v), float(np.std(v)))]
    rows = [{"allele": i + 1, "lr_hap": h, "vntr_bp": L, "repeats": L / UNIT,
             "n_reads": n, "sd_bp": sd} for i, (h, L, n, sd) in enumerate(alleles)]
    qc = {"n_spanning": len(reads), "n_spanning_no_hap": n_nohap,
          "n_haps_seen": len(by_hap), "n_alleles": len(alleles)}
    return rows, qc


def person_alleles(local_bam, min_reads=2):
    return call_alleles(collect_reads(local_bam), min_reads)


def _call_rows(base, reads):
    try:
        rows, qc = call_alleles(reads, expected=base.get("sr_hap_pair"))
        return [{**base, **r, **qc, "error": ""} for r in rows] or \
               [{**base, "allele": 0, **qc, "error": "no allele with >=2 spanning reads"}]
    except Exception as e:
        return [{**base, "allele": 0, "n_spanning": len(reads), "error": str(e)[:200]}]


def reads_path_for(out_path):
    return out_path.replace(".tsv", "_reads.tsv")


def run_people(people, out_path, tmp_dir="lr_tmp", refresh_every=40):
    """people: person_id, bam_uri, ancestry_pred, hap_pair (short-read).
    Writes one row per allele (or a failure row) to out_path, and every spanning
    read (person_id, lr_hap, vntr_bp) to <out>_reads.tsv, as it goes. Re-runnable."""
    os.makedirs(tmp_dir, exist_ok=True)
    rpath = reads_path_for(out_path)
    done = set()
    if os.path.exists(out_path):
        done = set(pd.read_csv(out_path, sep="\t")["person_id"].astype(str))
    todo = people[~people["person_id"].astype(str).isin(done)]
    refresh_token()
    for i, (_, p) in enumerate(todo.iterrows()):
        if i and i % refresh_every == 0:
            refresh_token()
        local = os.path.join(tmp_dir, f"{p['person_id']}.bam")
        base = {"person_id": p["person_id"], "ancestry_pred": p["ancestry_pred"],
                "sr_hap_pair": p["hap_pair"]}
        try:
            fetch_region(p["bam_uri"], local)
            reads = collect_reads(local)
            pd.DataFrame([{"person_id": p["person_id"], "lr_hap": h, "vntr_bp": L}
                          for h, L in reads], columns=READ_COLS).to_csv(
                rpath, sep="\t", index=False, mode="a", header=not os.path.exists(rpath))
            out = _call_rows(base, reads)
        except Exception as e:
            out = [{**base, "allele": 0, "error": str(e)[:200]}]
        finally:
            for f in (local, local + ".bai"):
                if os.path.exists(f):
                    os.remove(f)
        pd.DataFrame(out).reindex(columns=OUT_COLS).to_csv(
            out_path, sep="\t", index=False, mode="a", header=not os.path.exists(out_path))
    return pd.read_csv(out_path, sep="\t")


def recall(out_path, people):
    """Redo the allele calls from the saved reads (no fetching), e.g. after a rule
    change. People whose fetch failed keep their original failure row."""
    reads = pd.read_csv(reads_path_for(out_path), sep="\t", dtype={"person_id": str})
    reads["lr_hap"] = reads["lr_hap"].where(reads["lr_hap"].notna(), None)
    old = pd.read_csv(out_path, sep="\t", dtype={"person_id": str})
    info = people.assign(person_id=people["person_id"].astype(str)).set_index("person_id")
    by_p = {pid: list(zip(g["lr_hap"], g["vntr_bp"])) for pid, g in reads.groupby("person_id")}
    rows = []
    for pid in old["person_id"].unique():
        base = {"person_id": pid, "ancestry_pred": info.at[pid, "ancestry_pred"],
                "sr_hap_pair": info.at[pid, "hap_pair"]}
        if pid in by_p:
            rows += _call_rows(base, by_p[pid])
        else:
            o = old[old["person_id"] == pid].iloc[0]
            if str(o["error"]).startswith(("no allele", "uncertain")):
                rows += _call_rows(base, [])
            else:
                rows.append({**base, "allele": 0, "error": o["error"]})
    return pd.DataFrame(rows).reindex(columns=OUT_COLS)


# ---------------------------------------------------------------- summaries

def lr_hap_pair(alleles):
    """Haplotype pair seen in the long reads, sorted like the short-read hap_pair."""
    a = alleles[alleles["allele"] > 0]
    return a.groupby("person_id")["lr_hap"].apply(lambda s: "/".join(sorted(s)))


def suppress(counts, k=20):
    """Which cells to hide: counts 1 to k-1, plus enough extra cells that the hidden
    ones cannot be recovered by subtraction. Returns a boolean Series."""
    c = pd.Series(counts, dtype=float).fillna(0)
    hide = (c > 0) & (c < k)
    while 0 < c[hide].sum() < k:
        rest = c[~hide & (c > 0)]
        if rest.empty:
            break
        hide[rest.idxmin()] = True
    return hide


def summarise(alleles, hap_col="lr_hap", group_col="ancestry_pred", k=20):
    """Per haplotype and ancestry group (plus 'all'): people, median, IQR, 5th-95th
    percentiles of repeat count. No min or max (single people's values)."""
    a = alleles[alleles["allele"] > 0]
    out = []
    for hap, g in a.groupby(hap_col):
        parts = {grp: gg for grp, gg in g.groupby(group_col)}
        parts["all"] = g
        n = pd.Series({grp: gg["person_id"].nunique() for grp, gg in parts.items()})
        hide = suppress(n.drop("all"), k)
        if n["all"] < k:
            hide["all"] = True
        for grp, gg in parts.items():
            row = {hap_col: hap, group_col: grp}
            if hide.get(grp, False):
                row["people"] = f"<{k}" if n[grp] < k else "suppressed"
            else:
                q = gg["repeats"].quantile([0.05, 0.25, 0.5, 0.75, 0.95]).round(1)
                row.update({"people": int(n[grp]), "median": q[0.5],
                            "IQR": f"{q[0.25]}-{q[0.75]}", "p5_p95": f"{q[0.05]}-{q[0.95]}"})
            out.append(row)
    return pd.DataFrame(out)


def class_share(alleles, by=("lr_hap",), k=20):
    """Share of alleles in the conventional ranges (I 26-63, II 64-140, III 141-209),
    reported only after measuring. Hidden cells follow suppress()."""
    a = alleles[alleles["allele"] > 0].copy()
    r = a["repeats"].round()
    a["range"] = np.select([r.between(26, 63), r.between(64, 140), r.between(141, 209)],
                           ["I", "II", "III"], "other")
    out = []
    for key, g in a.groupby(list(by)):
        row = dict(zip(by, key if isinstance(key, tuple) else (key,)))
        if g["person_id"].nunique() < k:
            row["note"] = f"<{k} people, not shown"
        else:
            cnt = g["range"].value_counts().reindex(["I", "II", "III", "other"], fill_value=0)
            hide = suppress(cnt, k)
            for c in cnt.index:
                row[c] = "hidden" if hide[c] else round(cnt[c] / len(g), 3)
        out.append(row)
    return pd.DataFrame(out)


def masked_hist(values, people, bins, k=20):
    """People per bin, with hidden bins set to NaN so they are not drawn."""
    df = pd.DataFrame({"v": values, "p": people})
    df["bin"] = pd.cut(df["v"], bins, right=False)
    c = df.groupby("bin", observed=False)["p"].nunique()
    return c.mask(suppress(c, k))


def mixture_bic(values, k_max=3, seed=1):
    """Descriptive check for more than one peak: BIC for 1..k_max Gaussian components."""
    from sklearn.mixture import GaussianMixture
    x = np.asarray(values, dtype=float).reshape(-1, 1)
    res = []
    for k in range(1, k_max + 1):
        gm = GaussianMixture(k, random_state=seed, n_init=5).fit(x)
        res.append({"k": k, "bic": round(gm.bic(x), 1),
                    "means": np.round(np.sort(gm.means_.ravel()), 1).tolist(),
                    "weights": np.round(gm.weights_[np.argsort(gm.means_.ravel())], 3).tolist()})
    return pd.DataFrame(res)
