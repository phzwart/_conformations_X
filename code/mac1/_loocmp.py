"""Leave-one-crystal-out against the six-fold protocol.

Refits the series without each crystal in turn, scores that crystal, and compares the result
with the fold fits. Feeds the fold-size check recorded as F5 in the review folder.

Run with MAC1_DIR pointing at the working copy that holds data/ and d2.5/; it defaults
to this script's own folder. The deposited Mac1 datasets and phridge are external: see README.md.
"""
import os, sys, glob, pickle, json, numpy as np
from scipy.stats import binomtest, wilcoxon
MAC1_DIR = os.environ.get("MAC1_DIR", os.path.dirname(os.path.abspath(__file__)))
d = MAC1_DIR
os.chdir(d); sys.path.insert(0, d)
D = os.path.join(d, "d2.5", "bf")

loo = {}
for f in sorted(glob.glob(os.path.join(D, "loo", "loo_*.pkl"))):
    o = pickle.load(open(f, "rb")); loo[o["id"]] = o["E"]
fold = {}
for f in sorted(glob.glob(os.path.join(D, "k33_d0_[0-9].pkl"))):
    for k, v in pickle.load(open(f, "rb"))["E"].items():
        if isinstance(v, dict): fold[k] = v
cs = sorted(set(loo) & set(fold)); print("crystals: loo %d, fold %d, common %d" % (len(loo), len(fold), len(cs)))

def gain(E, a, b): return E[b] - E[a]
print("\n%-34s %10s %10s %10s %8s" % ("gain over scale and B", "fold", "LOO", "LOO-fold", "sign"))
res = {}
for lay in ["warp 1", "warp 2", "warp 3", "molecule B", "B field 3", "density 3"]:
    gf = np.array([gain(fold[c], "scale and B", lay) for c in cs])
    gl = np.array([gain(loo[c], "scale and B", lay) for c in cs])
    dd = gl - gf; pos = int((dd > 0).sum())
    print("%-34s %+10.4f %+10.4f %+10.4f %5d/%d  p %.3g"
          % (lay, np.median(gf), np.median(gl), np.median(dd), pos, len(dd), binomtest(pos, len(dd), 0.5).pvalue))
    res[lay] = dict(fold=float(np.median(gf)), loo=float(np.median(gl)),
                    diff=float(np.median(dd)), pos=pos, n=len(dd))
print("\nthe shared-field gain, warp 3 over strain")
gf = np.array([gain(fold[c], "stretch", "warp 3") for c in cs])
gl = np.array([gain(loo[c], "stretch", "warp 3") for c in cs])
print("  fold median %+.4f (%d/%d positive) | LOO median %+.4f (%d/%d positive)"
      % (np.median(gf), int((gf > 0).sum()), len(gf), np.median(gl), int((gl > 0).sum()), len(gl)))
print("  paired LOO - fold: median %+.5f, %d/%d higher, sign p %.3g, wilcoxon p %.3g"
      % (np.median(gl - gf), int((gl - gf > 0).sum()), len(gf),
         binomtest(int((gl - gf > 0).sum()), len(gf), 0.5).pvalue, wilcoxon(gl, gf).pvalue))
res["warp3_over_strain"] = dict(fold=float(np.median(gf)), loo=float(np.median(gl)))
json.dump(res, open(os.path.join(D, "loo_vs_fold.json"), "w"), indent=1)
print("\nwrote loo_vs_fold.json")


# ---- comparison against the six-fold protocol ----

import os, sys, glob, pickle, json, numpy as np
from scipy.stats import binomtest, wilcoxon

d = MAC1_DIR
os.chdir(d); sys.path.insert(0, d)
D = os.path.join(d, "d2.5", "bf")

loo, names = {}, {}
for f in sorted(glob.glob(os.path.join(D, "loo", "loo_*.pkl"))):
    o = pickle.load(open(f, "rb")); loo[int(o["n"])] = o["E"]; names[int(o["n"])] = o["id"]
fold = {}
for f in sorted(glob.glob(os.path.join(D, "k33_d0_[0-9].pkl"))):
    for k, v in pickle.load(open(f, "rb"))["E"].items():
        if isinstance(v, dict): fold[int(k)] = v
cs = sorted(set(loo) & set(fold)); print("common crystals:", len(cs))

print("\n%-26s %9s %9s %10s %12s" % ("gain over scale and B", "fold", "LOO", "LOO-fold", "higher"))
res = {}
for lay in ["warp 1", "warp 2", "warp 3", "molecule B", "B field 3", "density 3"]:
    gf = np.array([fold[c][lay] - fold[c]["scale and B"] for c in cs])
    gl = np.array([loo[c][lay] - loo[c]["scale and B"] for c in cs])
    dd = gl - gf; pos = int((dd > 0).sum())
    print("%-26s %+9.4f %+9.4f %+10.5f %7d/%d  p %.3g"
          % (lay, np.median(gf), np.median(gl), np.median(dd), pos, len(dd),
             binomtest(pos, len(dd), 0.5).pvalue))
    res[lay] = dict(fold=float(np.median(gf)), loo=float(np.median(gl)),
                    diff=float(np.median(dd)), higher=pos, n=len(dd))

gf = np.array([fold[c]["warp 3"] - fold[c]["stretch"] for c in cs])
gl = np.array([loo[c]["warp 3"] - loo[c]["stretch"] for c in cs])
print("\nshared displacement fields over strain")
print("  fold median %+.4f, %d/%d positive" % (np.median(gf), int((gf > 0).sum()), len(gf)))
print("  LOO  median %+.4f, %d/%d positive" % (np.median(gl), int((gl > 0).sum()), len(gl)))
print("  paired LOO-fold median %+.5f, %d/%d higher, sign p %.3g, wilcoxon p %.3g"
      % (np.median(gl - gf), int((gl - gf > 0).sum()), len(gf),
         binomtest(int((gl - gf > 0).sum()), len(gf), 0.5).pvalue, wilcoxon(gl, gf).pvalue))
res["warp3_over_strain"] = dict(fold=float(np.median(gf)), loo=float(np.median(gl)),
                                diff=float(np.median(gl - gf)))
worst = sorted(cs, key=lambda c: (loo[c]["B field 3"] - loo[c]["scale and B"]) -
                                 (fold[c]["B field 3"] - fold[c]["scale and B"]))[:3]
print("\nlargest drops from fold to LOO, full shared model:",
      [(names[c], round((loo[c]["B field 3"] - loo[c]["scale and B"]) -
                        (fold[c]["B field 3"] - fold[c]["scale and B"]), 4)) for c in worst])
json.dump(res, open(os.path.join(D, "loo_vs_fold.json"), "w"), indent=1)
print("\nwrote loo_vs_fold.json")
