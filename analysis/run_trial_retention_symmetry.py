"""Condition symmetry of trial retention across the collision and no-collision conditions.

Artifact rejection removes trials, and it could in principle remove more trials
from one condition. This script tests that assumption directly.

Delivered trials per condition come from the BIDS events files (crash_start /
no_crash_start markers). Retained trials per condition come from the per-trial
exports actually analyzed (ERP: splithalf_per_participant.csv; TF:
results_final/EEG_tf_causal/prestim_persubject.csv).

Tests, per analysis:
  1. Per participant Fisher exact test on the 2x2 table
     (retained, lost) x (collision, no-collision), Benjamini-Hochberg across 16.
  2. Group-level paired tests of the retention-rate difference
     (collision minus no-collision): paired t, Wilcoxon, sign-flip permutation.
  3. Direct dose-response check: correlation across participants between the
     retention-rate difference and the pre-stimulus spectral effect (dB). If
     differential trial loss generated the effect, larger asymmetry should track
     a larger effect.

Run: python analysis/run_trial_retention_symmetry.py
Environment: GALEA_BIDS points at the BIDS dataset root (the folder holding
sub-XXX/eeg); defaults to <repository>/BIDS.
"""
import csv
import json
import os

import numpy as np
from scipy.stats import fisher_exact, ttest_rel, wilcoxon, spearmanr, pearsonr

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIDS = os.environ.get("GALEA_BIDS", os.path.join(ROOT, "BIDS"))
SUBS = [1, 2, 3, 4, 6, 7, 8, 10, 11, 12, 13, 14, 15, 16, 17, 18]
SUBS_TF = None  # the TF export drops the participant without verified trial order

erp = {}
with open(os.path.join(ROOT, "results_final", "EEG_reliability", "splithalf_per_participant.csv")) as f:
    for row in csv.DictReader(f):
        erp[int(row["subject"].split("-")[1])] = (int(row["n_collision"]), int(row["n_no_collision"]))
tf = {}
with open(os.path.join(ROOT, "results_final", "EEG_tf_causal", "prestim_persubject.csv")) as f:
    for row in csv.DictReader(f):
        tf[int(row["sub"])] = (float(row["effect_dB"]), int(row["n_collision"]), int(row["n_nocollision"]))

rng = np.random.default_rng(2026)
out = {}
SUBS_TF = sorted(tf)
for label, counts, subs in (("ERP", erp, SUBS), ("TF", {s: (tf[s][1], tf[s][2]) for s in SUBS_TF}, SUBS_TF)):
    print(f"\n=== {label} per-trial export ===")
    print("sub  delivered C/N   retained C/N   lost C/N   retention C/N   diff(pp)   Fisher p")
    ps, diffs, rows = [], [], []
    for s in subs:
        eeg_dir = os.path.join(BIDS, f"sub-{s:03d}", "eeg")
        runs = ["run-01_", "run-02_"] if s == 11 else [""]  # sub-011 was acquired in two runs
        vals = []
        for run in runs:
            fpath = os.path.join(eeg_dir, f"sub-{s:03d}_task-vrCollisionHazard_{run}events.tsv")
            vals += [l.split("\t")[3] for l in open(fpath).read().splitlines()[1:]]
        dc, dn = vals.count("crash_start"), vals.count("no_crash_start")
        rc, rn = counts[s]
        lc, ln = dc - rc, dn - rn
        assert lc >= 0 and ln >= 0, (s, dc, dn, rc, rn)
        odds, p = fisher_exact([[rc, lc], [rn, ln]])
        ps.append(p)
        diff = 100 * (rc / dc - rn / dn)
        diffs.append(diff)
        rows.append(dict(sub=s, delivered_c=dc, delivered_n=dn, retained_c=rc, retained_n=rn,
                         lost_c=lc, lost_n=ln, retention_diff_pp=diff, fisher_p=p))
        print(f"{s:3d}   {dc:4d}/{dn:<4d}      {rc:4d}/{rn:<4d}     {lc:3d}/{ln:<3d}    "
              f"{100*rc/dc:5.1f}/{100*rn/dn:<5.1f}     {diff:+7.2f}     {p:.4f}")

    # Benjamini-Hochberg
    order = np.argsort(ps)
    q = np.empty(len(subs))
    prev = 1.0
    for rank, idx in enumerate(order[::-1]):
        prev = min(prev, ps[idx] * len(subs) / (len(subs) - rank))
        q[idx] = prev
    diffs = np.array(diffs)
    n = len(diffs)
    signs = rng.choice([-1, 1], size=(20000, n))
    perm = np.abs((signs * diffs).mean(axis=1))
    pperm = float((np.sum(perm >= abs(diffs.mean())) + 1) / (len(perm) + 1))
    try:
        w = wilcoxon(diffs)
        wp = w.pvalue
    except ValueError:
        wp = float("nan")
    print(f"\nRetention-rate difference (collision - no-collision), N={len(subs)}:")
    print(f"  mean {diffs.mean():+.2f} pp, SD {diffs.std(ddof=1):.2f}, range {diffs.min():+.2f} to {diffs.max():+.2f}")
    print(f"  sign-flip permutation p = {pperm:.4f}; Wilcoxon p = {wp:.4f}")
    print(f"  Fisher tests: min p = {min(ps):.4f}; BH-significant participants: {int((q < .05).sum())}/{len(subs)}")
    print(f"  total lost: collision {sum(r['lost_c'] for r in rows)}, no-collision {sum(r['lost_n'] for r in rows)}")
    out[label] = dict(rows=rows, mean_diff_pp=float(diffs.mean()), perm_p=pperm,
                      wilcoxon_p=float(wp), n_bh_sig=int((q < .05).sum()),
                      fisher_min_p=float(min(ps)), fisher_q=list(map(float, q)))

# dose-response: does retention asymmetry track the pre-stimulus spectral effect?
eff = np.array([tf[s][0] for s in SUBS_TF])
for label in ("ERP", "TF"):
    d = np.array([r["retention_diff_pp"] for r in out[label]["rows"] if r["sub"] in SUBS_TF])
    pr = pearsonr(d, eff)
    sr = spearmanr(d, eff)
    print(f"\nPre-stimulus spectral effect vs retention asymmetry ({label} counts):")
    print(f"  Pearson r = {pr.statistic:+.3f}, p = {pr.pvalue:.3f}; Spearman rho = {sr.statistic:+.3f}, p = {sr.pvalue:.3f}")
    out[label]["effect_vs_asymmetry"] = dict(pearson_r=float(pr.statistic), pearson_p=float(pr.pvalue),
                                             spearman_rho=float(sr.statistic), spearman_p=float(sr.pvalue))

with open(os.path.join(ROOT, "results_final", "EEG_reliability", "trial_retention_symmetry.json"), "w") as f:
    json.dump(out, f, indent=2)
print("\nWrote results_final/EEG_reliability/trial_retention_symmetry.json")
