"""Rank eight against rank three, scored on held-out crystals.

Feeds the displacement-rank paragraph in Results and the rank row of Table 1.

Run with MAC1_DIR pointing at the working copy that holds data/ and d2.5/; it defaults
to this script's own folder. The deposited Mac1 datasets and phridge are external: see README.md.
"""
import os, sys, glob, pickle, json
import numpy as np
from scipy.stats import binomtest
MAC1_DIR = os.environ.get("MAC1_DIR", os.path.dirname(os.path.abspath(__file__)))
d = MAC1_DIR
os.chdir(d); sys.path.insert(0, d)
D = os.path.join(d, "d2.5", "bf")

def load(tag):
    out = {}
    for f in sorted(glob.glob(os.path.join(D, tag + "_d0_[0-9].pkl"))):
        for k, v in pickle.load(open(f, "rb"))["E"].items():
            if isinstance(v, dict): out[k] = v
    return out

k8 = load("k83"); k3 = load("k33")
ks = sorted(set(k8) & set(k3)); res = {}

def rep(name, v):
    v = np.asarray(v, float); pos = int((v > 0).sum())
    p = binomtest(pos, len(v), 0.5).pvalue
    print("%-30s median %+.4f  mean %+.4f  %2d/%d  sign p %.3g" % (name, np.median(v), v.mean(), pos, len(v), p))
    res[name] = dict(median=float(np.median(v)), mean=float(v.mean()), pos=pos, n=len(v), p=float(p))

print("crystals:", len(ks))
print("\nsequential warp gains inside the rank-eight fit")
for j in range(4, 9):
    rep("warp %d over warp %d" % (j, j - 1), [k8[c]["warp %d" % j] - k8[c]["warp %d" % (j - 1)] for c in ks])
print()
rep("warp 8 over warp 3", [k8[c]["warp 8"] - k8[c]["warp 3"] for c in ks])
print("\nrank eight against rank three, same layer, same held-out crystal")
for lay in ["molecule B", "B field 3", "density 3"]:
    rep("k83 - k33 at " + lay, [k8[c][lay] - k3[c][lay] for c in ks])
print("\nabsolute medians")
for lay in ["scale and B", "warp 3", "warp 8", "B field 3", "density 3"]:
    print("  %-14s k33 %.4f   k83 %.4f" % (lay, np.median([k3[c].get(lay, np.nan) for c in ks]), np.median([k8[c][lay] for c in ks])))
json.dump(res, open(os.path.join(D, "rank8_vs_rank3.json"), "w"), indent=1)
print("\nwrote rank8_vs_rank3.json")
