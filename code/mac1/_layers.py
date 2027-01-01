"""Layers of the deformation scored on held-out crystals.

Mean held-out log-likelihood per observation over the 34 crystals, one layer added at a time,
and the replacement rows. Produces the layer table.

Run with MAC1_DIR pointing at the working copy that holds data/ and d2.5/; it defaults to this
script's own folder. The deposited Mac1 datasets and phridge are external: see README.md.
"""
import os
import sys; MAC1_DIR = os.environ.get("MAC1_DIR", os.path.dirname(os.path.abspath(__file__)))
os.chdir(MAC1_DIR); sys.path.insert(0, MAC1_DIR)
import pickle, numpy as np
E = {}
for k in range(6):
    z = pickle.load(open("d2.5/bf/k33_d0_%d.pkl"%k,"rb"))
    for n, e in z["E"].items(): E[n] = e
ks = sorted(E); N=len(ks)
order = ["scale and B","rigid","stretch","warp 1","warp 2","warp 3",
         "molecule B","B field 1","B field 2","B field 3",
         "B field random","B field, no warp"]
print("%-22s %10s %10s %10s" % ("stage","held-out mean","gain","improved"))
prev=None
for s in order:
    v = np.array([E[n][s] for n in ks]); m = v.mean()
    if prev is None: print("%-22s %10.4f %10s %10s" % (s, m, "--", "--"))
    else:
        d = v - np.array([E[n][prev] for n in ks])
        print("%-22s %10.4f %+10.4f %7d/%d" % (s, m, d.mean(), (d>0).sum(), N))
    prev = s if s not in ("B field random","B field, no warp") else prev
print()
for a,b,nm in (("warp 3","stretch","three displacement fields over strain"),
               ("B field 3","molecule B","three modifier fields over the B contrast"),
               ("B field 3","stretch","displacement and modifier together over strain")):
    d = np.array([E[n][a]-E[n][b] for n in ks])
    print("%-50s %+8.4f  %d/%d" % (nm, d.mean(), (d>0).sum(), N))
print("\nstages available:", [s for s in E[ks[0]] if "random" in s or "no warp" in s or "no B" in s])