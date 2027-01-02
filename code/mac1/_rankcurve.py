"""Held-out gain against displacement rank, one to eight: cumulative over strain and per component.

Feeds the rank figure and the claim that rank three is supported by the shape of the curve.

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
E = {}
for f in sorted(glob.glob(os.path.join(D, "k83_d0_[0-9].pkl"))):
    for k, v in pickle.load(open(f, "rb"))["E"].items():
        if isinstance(v, dict): E[k] = v
cs = sorted(E); print("crystals", len(cs))
lay = ["stretch"] + ["warp %d" % k for k in range(1, 9)]
Y = np.array([[E[c][l] for l in lay] for c in cs])          # 34 x 9
cum = Y[:, 1:] - Y[:, :1]                                    # gain over strain
inc = np.diff(Y, axis=1)                                     # per-component increment
print("\nk  median cumulative   median increment   improved   sign p")
for j in range(8):
    pos = int((inc[:, j] > 0).sum()); p = binomtest(pos, 34, 0.5).pvalue
    print("%d  %+.4f            %+.5f          %2d/34     %.3g"
          % (j + 1, np.median(cum[:, j]), np.median(inc[:, j]), pos, p))
np.save(os.path.join(D, "rank_curve_cum.npy"), cum); np.save(os.path.join(D, "rank_curve_inc.npy"), inc)
print("\ncumulative at rank 3 %+.4f, at rank 8 %+.4f, difference %+.4f"
      % (np.median(cum[:, 2]), np.median(cum[:, 7]), np.median(cum[:, 7] - cum[:, 2])))
print("crystals improving from rank 3 to rank 8: %d/34" % int((cum[:, 7] - cum[:, 2] > 0).sum()))
