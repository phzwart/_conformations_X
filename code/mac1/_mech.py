"""First-order prediction of R-free's change against the measured change.

Tests whether the sign term in R's response accounts for which crystals R-free rewards.
Feeds the appendix on where R-free places its optimum.

Run with MAC1_DIR pointing at the working copy that holds data/ and d2.5/; it defaults
to this script's own folder. The deposited Mac1 datasets and phridge are external: see README.md.
"""
import os
import json, numpy as np
from collections import defaultdict
from scipy.stats import spearmanr, pearsonr, binomtest

MAC1_DIR = os.environ.get("MAC1_DIR", os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(MAC1_DIR, "d2.5", "bf") + os.sep
mech = json.load(open(D + "rfree_sign_mechanism.json"))
rows = json.load(open(D + "sens_nll_vs_r.json"))
meas = defaultdict(dict)
for r in rows:
    meas[(r["crystal"], r["half"])][r["t"]] = (r["ll"], r.get("R_free_all"))
P, Mm, LL, FT = [], [], [], []
for m in mech:
    key = (m["crystal"], m["half"])
    d = meas.get(key)
    if not d or d[1.0][1] is None or d[0.0][1] is None: continue
    P.append(m["dR_pred"]); Mm.append(d[1.0][1] - d[0.0][1])
    LL.append(d[1.0][0] - d[0.0][0]); FT.append(m["frac_toward"])
P, Mm, LL, FT = map(np.array, (P, Mm, LL, FT))
print("curves", len(P))
print("\nfirst-order prediction against the measured change in R-free at the fitted amplitude")
print("  pearson r %+.3f   spearman r %+.3f   signs agree %d/%d"
      % (pearsonr(P, Mm)[0], spearmanr(P, Mm)[0], int(((P > 0) == (Mm > 0)).sum()), len(P)))
print("  predicted median %+.2e, measured median %+.2e" % (np.median(P), np.median(Mm)))
print("\nsign of the measured change: %d of %d curves improve R-free, sign p %.3g"
      % (int((Mm < 0).sum()), len(Mm), binomtest(int((Mm < 0).sum()), len(Mm), 0.5).pvalue))
print("likelihood gain positive in %d of %d curves" % (int((LL > 0).sum()), len(LL)))
print("\nfraction of held-out reflections the field moves toward the observed amplitude")
print("  median %.4f  range %.4f-%.4f  curves above one half: %d of %d"
      % (np.median(FT), FT.min(), FT.max(), int((FT > 0.5).sum()), len(FT)))
print("  correlation with the measured change in R-free: spearman r %+.3f" % spearmanr(FT, Mm)[0])
json.dump({"pred": P.tolist(), "meas": Mm.tolist(), "ll": LL.tolist(), "frac_toward": FT.tolist()},
          open(D + "rfree_mechanism_summary.json", "w"), indent=1)
print("\nwrote rfree_mechanism_summary.json")
