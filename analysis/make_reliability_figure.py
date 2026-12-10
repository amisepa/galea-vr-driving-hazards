"""Figure 6: split-half reliability of the post-stimulus ERP effects.

Reads results_final/EEG_reliability/splithalf_values.npz (written by
analysis/run_reliability_splithalf.py) and draws two panels:
  A  distribution of the split-half correlation between the two halves'
     group difference maps, post-stimulus versus pre-stimulus (negative control)
  B  cross-validated effect size on the held-out half, where the peak channel
     and latency were selected on the other half only

Run: python analysis/make_reliability_figure.py
Cedric Cannard, 2026. GPL-3.0 (see the repository LICENSE).
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NPZ = os.path.join(ROOT, "results_final", "EEG_reliability", "splithalf_values.npz")
# The figure folder: public repository uses figures/, the manuscript build uses manuscript/figures/.
FIGDIR = os.path.join(ROOT, "figures")
if not os.path.isdir(FIGDIR):
    FIGDIR = os.path.join(ROOT, "manuscript", "figures")
OUT = os.path.join(FIGDIR, "figure6_reliability.png")

POST = "#2166ac"   # blue, matches the post-stimulus effects in the other figures
PRE = "#7f7f7f"    # neutral grey for the negative control

z = np.load(NPZ)
fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.6))

for ax, key, xlabel, title in [
    (axes[0], "map_r", "Split-half correlation of the difference map (r)",
     "A  Internal consistency"),
    (axes[1], "crossval_d_halfB", "Cohen's d on the held-out half",
     "B  Cross-validated reproduction"),
]:
    post = z[f"post_{key}"]
    pre = z[f"pre_{key}"]
    lo = min(post.min(), pre.min())
    hi = max(post.max(), pre.max())
    bins = np.linspace(lo, hi, 41)
    ax.hist(pre, bins=bins, color=PRE, alpha=0.75, label=f"Pre-stimulus (control), median {np.median(pre):.2f}")
    ax.hist(post, bins=bins, color=POST, alpha=0.75, label=f"Post-stimulus, median {np.median(post):.2f}")
    ax.axvline(0, color="k", lw=0.8, ls=":")
    ax.set_xlabel(xlabel, fontsize=9)
    ax.set_ylabel("Split-halves (of 1000)", fontsize=9)
    ax.set_title(title, fontsize=10, loc="left")
    ax.tick_params(labelsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(fontsize=8, frameon=False, loc="upper left" if key == "map_r" else "upper right")

fig.tight_layout()
fig.savefig(OUT, dpi=300)
print("Wrote", OUT)
print(f"post map r median {np.median(z['post_map_r']):.3f}; pre {np.median(z['pre_map_r']):.3f}")
print(f"post held-out d median {np.median(z['post_crossval_d_halfB']):.2f}; "
      f"pre {np.median(z['pre_crossval_d_halfB']):.2f}")
