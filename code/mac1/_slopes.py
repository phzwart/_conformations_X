"""Do the two halves of the reflections agree on the sign of R-free's slope?

Separates a reproducible split among the crystals from noise.
Feeds the paragraph on the gain in the currency of R.

Run with MAC1_DIR pointing at the working copy that holds data/ and d2.5/; it defaults
to this script's own folder. The deposited Mac1 datasets and phridge are external: see README.md.
"""
import os
import json, numpy as np
from collections import defaultdict
from scipy.stats import spearmanr, mannwhitneyu

MAC1_DIR = os.environ.get("MAC1_DIR", os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(MAC1_DIR, "d2.5", "bf") + os.sep
rows = json.load(open(D + "sens_nll_vs_r.json"))
cur = defaultdict(dict)
for r in rows:
    cur[(r["crystal"], r["half"])][r["t"]] = (r["ll"], r.get("R_free_all"), r.get("n_free"))
per = defaultdict(list)
for (c, h), d in cur.items():
    tt = sorted(d)
    rf = np.array([d[t][1] for t in tt], float); ll = np.array([d[t][0] for t in tt], float)
    if np.isnan(rf).any(): continue
    i1 = tt.index(1.0)
    per[c].append(dict(slope=rf[-1] - rf[0], rf_gain=rf[0] - rf[i1],      # positive = field lowers R-free
                       ll_gain=ll[i1] - ll[0], base_rf=rf[0], llmax=tt[int(np.argmax(ll))]))
cs = sorted(per)
slope = np.array([np.mean([v["slope"] for v in per[c]]) for c in cs])
llg   = np.array([np.mean([v["ll_gain"] for v in per[c]]) for c in cs])
rfg   = np.array([np.mean([v["rf_gain"] for v in per[c]]) for c in cs])
base  = np.array([np.mean([v["base_rf"] for v in per[c]]) for c in cs])
llmax = np.array([np.mean([v["llmax"] for v in per[c]]) for c in cs])
print("crystals", len(cs))
wants_more = slope < 0
print("R-free falls as the field grows (wants more): %d | rises (wants none): %d"
      % (wants_more.sum(), (~wants_more).sum()))
for nm, v in (("likelihood gain at t=1", llg), ("baseline R-free", base),
              ("likelihood argmax", llmax), ("R-free change at t=1", rfg)):
    r, p = spearmanr(slope, v)
    u, pu = mannwhitneyu(v[wants_more], v[~wants_more])
    print("  vs %-22s spearman r %+.3f p %.3g | group medians %.4g vs %.4g, MWU p %.3g"
          % (nm, r, p, np.median(v[wants_more]), np.median(v[~wants_more]), pu))
print("\nmean likelihood argmax: wants-more %.2f, wants-none %.2f" % (llmax[wants_more].mean(), llmax[~wants_more].mean()))
json.dump({"crystal": cs, "rfree_slope": slope.tolist(), "ll_gain": llg.tolist(),
           "baseline_rfree": base.tolist()}, open(D + "rfree_slope_groups.json", "w"), indent=1)
print("wrote rfree_slope_groups.json")
