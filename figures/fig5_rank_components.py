"""Held-out evidence on the displacement rank: cumulative gain and per-component increment.

Build code for figures/fig5_rank_components.pdf, as the figure in the paper was drawn.
Run with MAC1_DIR pointing at the analysis working copy; it defaults to code/mac1 beside this file.
"""
import os
try:  # load Claude Science's figure helpers
    exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    print("figure helpers not loaded")
    apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}

import numpy as np, matplotlib.pyplot as plt
from scipy.stats import binomtest
MAC1_DIR = os.environ.get("MAC1_DIR",
    os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "code", "mac1"))
D = os.path.join(MAC1_DIR, "d2.5", "bf") + os.sep
cum = np.load(D + "rank_curve_cum.npy"); inc = np.load(D + "rank_curve_inc.npy")
n = cum.shape[0]; ks = np.arange(1, 9)
med_c = np.median(cum, 0); med_i = np.median(inc, 0)
imp = [int((inc[:, j] > 0).sum()) for j in range(8)]
sig = [binomtest(imp[j], n, 0.5).pvalue < 0.05 for j in range(8)]
print("median cumulative", np.round(med_c, 4).tolist())
print("median increment", np.round(med_i, 5).tolist(), "improved", imp)

apply_figure_style(sizes=(11, 10, 9))
fig, (axA, axB) = plt.subplots(1, 2, figsize=(6.3, 3.2), layout="constrained")

for i in range(n):
    axA.plot(ks, cum[i], color="#9aa0a6", lw=0.5, alpha=0.45, zorder=1)
axA.plot(ks, med_c, color="#1b5e9c", lw=2.0, marker="o", ms=4.5, zorder=3)
axA.set_xlabel("Displacement components in the series")
axA.set_ylabel("Gain per observation")
axA.set_title("Held-out crystals, cumulative")
axA.set_xticks(ks); axA.margins(0.06)
goodness_arrow(axA, "higher = better", loc="lower right")

spread = np.linspace(-0.26, 0.26, n)
for j in range(8):
    axB.plot(j + 1 + spread, np.sort(inc[:, j]), ls="none", marker="o", ms=2.2,
             mfc="#9aa0a6", mec="none", alpha=0.6, zorder=1)
    axB.plot([j + 1 - 0.34, j + 1 + 0.34], [med_i[j]] * 2, zorder=3, lw=2.4,
             color="#1b5e9c" if sig[j] else "#b0b6bb", solid_capstyle="butt")
axB.axhline(0, color="#6B6B6B", lw=0.7, zorder=0)
axB.set_xlabel("Component added")
axB.set_ylabel("Increment per observation")
axB.set_title("Held-out crystals, per component")
axB.set_xticks(ks); axB.margins(0.06)

fig.legend(handles=[plt.Line2D([], [], color="#1b5e9c", lw=2.4, label="median, sign test $p<0.05$"),
                    plt.Line2D([], [], color="#b0b6bb", lw=2.4, label="median, not significant"),
                    plt.Line2D([], [], color="#9aa0a6", lw=0, marker="o", ms=2.6, alpha=0.6,
                               label="one crystal (%d held out)" % n)],
           loc="outside lower center", ncols=3)
panel_letter(axA, "a", dx=-0.17, dy=1.07); panel_letter(axB, "b", dx=-0.17, dy=1.07)

# Shows: Rank of the displacement series: left, cumulative held-out gain against number of components, one grey line per crystal with the median in blue; right, the increment each component adds, median bar blue where a sign test over crystals is significant. Median gain reaches +0.0187 at three components and +0.0195 at eight.
# Methods: fig5_rank_components.pdf
# 1. Six fold fits of the shared model with eight displacement fields and three modifier fields; each crystal is scored against the series estimated without its fold.
# 2. For each held-out crystal the predictive log-likelihood per observation is read at each layer of that fit, from strain through the eighth displacement component.
# 3. Left panel: the gain of each layer over the strain layer, one grey line per crystal, median in blue.
# 4. Right panel: the increment each component adds over the one before it, points spread evenly and sorted within each column, median as a bar.
# 5. A median bar is blue where a sign test over the 34 crystals gives p below 0.05 and grey otherwise.
fig.savefig("fig5_rank_components.pdf")
check_figure(fig, "fig5_rank_components.pdf", final_width_in=7.2, min_pt=8)
plt.close(fig)
