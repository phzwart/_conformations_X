"""Where R-free takes its minimum on the measured amplitude grid, against where the likelihood peaks.

No curve is fitted and no crystal is selected: the comparison is read straight off the grid.
Feeds the paragraph on the gain in the currency of R.

Run with MAC1_DIR pointing at the working copy that holds data/ and d2.5/; it defaults
to this script's own folder. The deposited Mac1 datasets and phridge are external: see README.md.
"""
import os
import json, numpy as np
from collections import defaultdict
from scipy.stats import binomtest

MAC1_DIR = os.environ.get("MAC1_DIR", os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(MAC1_DIR, "d2.5", "bf") + os.sep
rows = json.load(open(D + "sens_nll_vs_r.json"))
print("rows", len(rows), "| keys", sorted(rows[0].keys())[:12])
cur = defaultdict(dict)
for r in rows:
    cur[(r["crystal"], r["half"])][r["t"]] = (r["ll"], r.get("R_free_all"))
ts = sorted({r["t"] for r in rows})
print("grid t:", ts)
nll_arg, rf_arg = [], []
for k, d in sorted(cur.items()):
    tt = sorted(d)
    ll = np.array([d[t][0] for t in tt]); rf = np.array([d[t][1] for t in tt], float)
    if np.isnan(rf).any(): continue
    nll_arg.append(tt[int(np.argmax(ll))]); rf_arg.append(tt[int(np.argmin(rf))])
nll_arg = np.array(nll_arg); rf_arg = np.array(rf_arg)
n = len(nll_arg); print("\ncurves with a complete grid:", n)
print("likelihood argmax  median %.2f  IQR %.2f-%.2f  | counts %s"
      % (np.median(nll_arg), *np.percentile(nll_arg, [25, 75]),
         dict(zip(*np.unique(nll_arg, return_counts=True)))))
print("R-free  argmin     median %.2f  IQR %.2f-%.2f  | counts %s"
      % (np.median(rf_arg), *np.percentile(rf_arg, [25, 75]),
         dict(zip(*np.unique(rf_arg, return_counts=True)))))
d = rf_arg - nll_arg; pos = int((d > 0).sum()); tie = int((d == 0).sum())
print("\nR-free argmin minus likelihood argmax: median %+.2f, above in %d of %d, equal in %d, sign p %.3g"
      % (np.median(d), pos, n, tie, binomtest(pos, n - tie, 0.5).pvalue if n - tie else 1.0))
print("R-free argmin at the grid maximum (%.1f): %d of %d" % (ts[-1], int((rf_arg == ts[-1]).sum()), n))
json.dump({"t_grid": ts, "nll_argmax": nll_arg.tolist(), "rfree_argmin": rf_arg.tolist()},
          open(D + "argmin_on_grid.json", "w"), indent=1)
print("wrote argmin_on_grid.json")
