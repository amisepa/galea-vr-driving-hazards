"""Split-half reliability of the collision versus no-collision ERP effects.

Motivation: the platform paper claims that a wireless dry-electrode VR headset
yields reproducible event-related effects. Cluster-corrected p-values do not
show that. This script quantifies internal consistency directly from the
per-trial ERP exports used by analysis/rerun_final_stats.m.

Three analyses, all on the same per-trial data and all with 1000 random
condition-stratified split-halves per participant (seed 2026), plus the
deterministic odd/even split:

  1. Map reliability. Per participant and half, the mean collision-minus-
     no-collision waveform at every channel and time point. The two halves'
     group maps are correlated across channels x time points. Reported with
     Spearman-Brown correction. The pre-stimulus window is the negative
     control: it contains no condition effect, so its map reliability should
     be near zero.

  2. Cross-validated effect reproduction (unbiased). The peak |t| channel and
     latency are located on half A only, a +/-50 ms window is placed around
     that latency at that channel, and Cohen's d is then computed on half B,
     which played no part in choosing the location.

  3. Reported-cluster reliability (descriptive, NOT unbiased). Per-trial
     amplitudes averaged over each published post-stimulus cluster mask, then
     split-half correlation of the contrast across participants with
     Spearman-Brown correction. The clusters were selected on the full data,
     so these values are optimistic by construction and are labelled as such.

Inputs : <study_data>/sub-*/ERP_EEG_new.mat (+ ERP_EEG2_new.mat for sub-011),
         results_final/EEG_time/post-stim/primary/MAIN_stats.mat (v7.3, h5py)
Outputs: results_final/EEG_reliability/splithalf_summary.csv
         results_final/EEG_reliability/splithalf_values.npz
         results_final/EEG_reliability/splithalf_per_participant.csv

Run: python analysis/run_reliability_splithalf.py  (numpy, scipy, h5py)

Cedric Cannard, 2026. GPL-3.0 (see the repository LICENSE).
"""

import json
import os

import h5py
import numpy as np
import scipy.io as sio
from scipy.stats import rankdata

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# Folder holding the per-subject exports (sub-*/ERP_EEG_new.mat). Point the
# GALEA_DATA environment variable at it; defaults to <repository>/study_data.
DATA = os.environ.get("GALEA_DATA", os.path.join(ROOT, "study_data"))
OUT = os.path.join(ROOT, "results_final", "EEG_reliability")
NEW_ORDER = ["Fp1", "Fp2", "F1", "F2", "CZ", "C3", "C4", "PZ", "P3", "P4", "O1", "O2"]
EXCLUDE = {"sub-000", "sub-005", "sub-009"}  # pilot, 27 trials/condition, signal quality
N_SPLITS = 1000
SEED = 2026
WINDOWS = {"post": (0.0, 1200.0), "pre": (-1200.0, -1.0)}
# Published post-stimulus clusters (results_final/EEG_time/post-stim/primary/MAIN_clusters.csv)
CLUSTERS = {"cluster1_363_665ms": (362.9, 665.4), "cluster2_778_1198ms": (778.2, 1197.7)}


def load_participants():
    """Return {subject: {'crash': array(chan, time, trial), 'nocrash': ...}}, times."""
    subs = sorted(s for s in os.listdir(DATA) if s.startswith("sub-") and s not in EXCLUDE)
    out, times = {}, None
    for sub in subs:
        f = os.path.join(DATA, sub, "ERP_EEG_new.mat")
        d = sio.loadmat(f)
        if sub == "sub-011":  # second export holds the remaining trials
            d2 = sio.loadmat(os.path.join(DATA, sub, "ERP_EEG2_new.mat"))
            assert not np.array_equal(d["crash"][0, 0]["data"], d2["crash"][0, 0]["data"])
            for cond in ("crash", "no_crash"):
                d[cond][0, 0]["data"] = np.concatenate(
                    [d[cond][0, 0]["data"], d2[cond][0, 0]["data"]], axis=2)
        labels = [str(x[0]) for x in d["chanlocs"]["labels"][0]]
        idx = [labels.index(c) for c in NEW_ORDER]
        times = d["crash"][0, 0]["times"].ravel()
        out[sub] = {"crash": d["crash"][0, 0]["data"][idx, :, :],
                    "nocrash": d["no_crash"][0, 0]["data"][idx, :, :]}
        print(f"  {sub}: {out[sub]['crash'].shape[2]} collision, "
              f"{out[sub]['nocrash'].shape[2]} no-collision trials", flush=True)
    return out, times


def cluster_masks(times):
    """Channel x time boolean masks for the two published clusters (h5py, v7.3)."""
    p = os.path.join(ROOT, "results_final", "EEG_time", "post-stim", "primary", "MAIN_stats.mat")
    with h5py.File(p, "r") as f:
        raw = np.array(f["mask"])
        print("  mask values:", np.unique(raw), flush=True)  # cluster labels, not 0/1
        mask = raw > 0
    tpost = times[(times >= 0) & (times <= 1200)]
    if mask.shape[0] != len(NEW_ORDER):  # stored time x channel
        mask = mask.T
    assert mask.shape == (len(NEW_ORDER), len(tpost)), mask.shape
    masks = {}
    for name, (t0, t1) in CLUSTERS.items():
        sel = (tpost >= t0) & (tpost <= t1)
        m = np.zeros_like(mask)          # full post-stimulus window, cluster points only
        m[:, sel] = mask[:, sel]
        assert m.any(), name
        masks[name] = m
        print(f"  {name}: {int(m.any(axis=1).sum())} channels, "
              f"{tpost[sel][0]:.0f}-{tpost[sel][-1]:.0f} ms, {int(m.sum())} points", flush=True)
    return masks, tpost


def split_indices(n, rng, n_splits):
    """(n_splits, n) boolean: True = half A. Condition-stratified, equal sizes."""
    s = np.zeros((n_splits, n), dtype=bool)
    for i in range(n_splits):
        perm = rng.permutation(n)
        s[i, perm[: n // 2]] = True
    return s


def half_means(x, splits):
    """x (trials, features) -> per-split half means, each (n_splits, features)."""
    n = x.shape[0]
    a = splits.astype(np.float64) @ x / splits.sum(axis=1, keepdims=True)
    b = (~splits).astype(np.float64) @ x / (~splits).sum(axis=1, keepdims=True)
    return a, b


def sb(r):
    """Spearman-Brown full-length correction."""
    return 2.0 * r / (1.0 + r)


def corr_rows(a, b):
    """Row-wise Pearson correlation between two (n_splits, features) arrays."""
    a = a - a.mean(axis=1, keepdims=True)
    b = b - b.mean(axis=1, keepdims=True)
    denom = np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1)
    return np.einsum("ij,ij->i", a, b) / denom


def describe(x):
    return {"median": float(np.median(x)),
            "ci_low": float(np.percentile(x, 2.5)),
            "ci_high": float(np.percentile(x, 97.5)),
            "mean": float(np.mean(x))}


def main():
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(SEED)
    print("Loading per-trial ERP exports:", flush=True)
    data, times = load_participants()
    subs = list(data)
    print("Reading published cluster masks:", flush=True)
    masks, tpost = cluster_masks(times)

    summary = {}
    store = {}

    # ---------- analyses 1 and 2: map reliability and cross-validated d ----------
    for win, (t0, t1) in WINDOWS.items():
        ti = np.where((times >= t0) & (times <= t1))[0]
        tw = times[ti]
        diffs_a, diffs_b = [], []
        for sub in subs:
            xa = data[sub]["crash"][:, ti, :].reshape(len(NEW_ORDER) * len(ti), -1).T
            xb = data[sub]["nocrash"][:, ti, :].reshape(len(NEW_ORDER) * len(ti), -1).T
            ca_a, ca_b = half_means(xa, split_indices(xa.shape[0], rng, N_SPLITS))
            nc_a, nc_b = half_means(xb, split_indices(xb.shape[0], rng, N_SPLITS))
            diffs_a.append(ca_a - nc_a)
            diffs_b.append(ca_b - nc_b)
        da = np.stack(diffs_a, axis=1)  # (splits, subjects, features)
        db = np.stack(diffs_b, axis=1)
        nfeat = da.shape[2]

        # 1. group map correlation between halves, Spearman-Brown corrected
        ga = da.mean(axis=1)
        gb = db.mean(axis=1)
        r_map = corr_rows(ga, gb)
        summary[f"{win}_map_r"] = describe(r_map)
        summary[f"{win}_map_r_spearman_brown"] = describe(sb(r_map))
        store[f"{win}_map_r"] = r_map

        # 2. peak located on half A, effect size measured on half B
        ta = da.mean(axis=1) / (da.std(axis=1, ddof=1) / np.sqrt(len(subs)))
        peak = np.argmax(np.abs(ta), axis=1)
        peak_chan, peak_time = np.unravel_index(peak, (len(NEW_ORDER), len(ti)))
        d_b = np.empty(N_SPLITS)
        same_sign = np.empty(N_SPLITS, dtype=bool)
        in_cluster = np.zeros(N_SPLITS, dtype=bool)
        for i in range(N_SPLITS):
            c = peak_chan[i]
            tsel = np.abs(tw - tw[peak_time[i]]) <= 50.0
            feat = c * len(ti) + np.where(tsel)[0]
            va = da[i][:, feat].mean(axis=1)
            vb = db[i][:, feat].mean(axis=1)
            d_b[i] = vb.mean() / vb.std(ddof=1)
            same_sign[i] = np.sign(d_b[i]) == np.sign(va.mean() / va.std(ddof=1))
            if win == "post":
                # exact membership: the peak itself must be a cluster point at that channel
                in_cluster[i] = any(m[c, peak_time[i]] for m in masks.values())
        summary[f"{win}_crossval_d_halfB"] = describe(d_b)
        summary[f"{win}_crossval_same_sign_pct"] = float(100 * same_sign.mean())
        summary[f"{win}_crossval_median_abs_d_halfB"] = float(np.median(np.abs(d_b)))
        if win == "post":
            summary["post_crossval_peak_in_published_cluster_pct"] = float(100 * in_cluster.mean())
        store[f"{win}_crossval_d_halfB"] = d_b
        print(f"{win}: map r (SB) = {np.median(sb(r_map)):.3f}; "
              f"cross-validated d on held-out half = {np.median(d_b):.2f}; "
              f"same sign in {100 * same_sign.mean():.1f}% of splits", flush=True)
        del da, db, diffs_a, diffs_b

    # ---------- analysis 3: per-participant contrast at the published clusters ----------
    ti = np.where((times >= 0) & (times <= 1200))[0]
    per_participant = []
    for name, m in masks.items():
        ca_all, cb_all = [], []
        for sub in subs:
            crash = data[sub]["crash"][:, ti, :][m, :].T   # (trials, points)
            nocr = data[sub]["nocrash"][:, ti, :][m, :].T
            a1, b1 = half_means(crash, split_indices(crash.shape[0], rng, N_SPLITS))
            a2, b2 = half_means(nocr, split_indices(nocr.shape[0], rng, N_SPLITS))
            ca_all.append((a1 - a2).mean(axis=1))
            cb_all.append((b1 - b2).mean(axis=1))
        ca = np.stack(ca_all, axis=1)  # (splits, subjects)
        cb = np.stack(cb_all, axis=1)
        r = corr_rows(ca, cb)  # rows = splits, columns = participants
        summary[f"{name}_contrast_r"] = describe(r)
        summary[f"{name}_contrast_r_spearman_brown"] = describe(sb(r))
        store[f"{name}_contrast_r"] = r
        print(f"{name}: contrast split-half r = {np.median(r):.3f}, "
              f"Spearman-Brown = {np.median(sb(r)):.3f}", flush=True)
        for j, sub in enumerate(subs):
            per_participant.append({"subject": sub, "cluster": name,
                                    "n_collision": data[sub]["crash"].shape[2],
                                    "n_no_collision": data[sub]["nocrash"].shape[2],
                                    "contrast_full_sample_uV": float(
                                        data[sub]["crash"][:, ti, :][m, :].mean()
                                        - data[sub]["nocrash"][:, ti, :][m, :].mean())})

    # ---------- odd/even deterministic split, for the record ----------
    odd_even = {}
    for name, m in masks.items():
        a, b = [], []
        for sub in subs:
            vals = []
            for cond in ("crash", "nocrash"):
                x = data[sub][cond][:, ti, :][m, :].mean(axis=0)
                vals.append((x[0::2].mean(), x[1::2].mean()))
            a.append(vals[0][0] - vals[1][0])
            b.append(vals[0][1] - vals[1][1])
        r = np.corrcoef(a, b)[0, 1]
        odd_even[name] = {"r": float(r), "spearman_brown": float(sb(r))}
    summary["odd_even"] = odd_even

    # ---------- write ----------
    rows = []
    for k, v in summary.items():
        if isinstance(v, dict) and "median" in v:
            rows.append({"measure": k, "median": v["median"], "mean": v["mean"],
                         "ci_low": v["ci_low"], "ci_high": v["ci_high"]})
        elif not isinstance(v, dict):
            rows.append({"measure": k, "median": v, "mean": v, "ci_low": "", "ci_high": ""})
    for name, v in odd_even.items():
        rows.append({"measure": f"{name}_odd_even_r", "median": v["r"], "mean": v["r"],
                     "ci_low": "", "ci_high": ""})
        rows.append({"measure": f"{name}_odd_even_spearman_brown", "median": v["spearman_brown"],
                     "mean": v["spearman_brown"], "ci_low": "", "ci_high": ""})
    import csv
    with open(os.path.join(OUT, "splithalf_summary.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["measure", "median", "mean", "ci_low", "ci_high"])
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(OUT, "splithalf_per_participant.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(per_participant[0]))
        w.writeheader()
        w.writerows(per_participant)
    np.savez_compressed(os.path.join(OUT, "splithalf_values.npz"), **store)
    with open(os.path.join(OUT, "splithalf_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("\nWrote", OUT, flush=True)


if __name__ == "__main__":
    main()
