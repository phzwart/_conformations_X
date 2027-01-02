"""Randomised-displacement control on the warp-plus-modifier fit.
Scores, on each held-out crystal: strain alone, the three fitted displacement fields,
and three random displacement fields of the same size and per-level variance.
Mirrors layers4's sc(), with vw added so V[0] can be swapped for a random draw.
Reads the saved folds; refits nothing."""
import os, sys, pickle, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bf
from bf import *
import numpy as np

OUTF = DD / "warprand.pkl"

def score_one(M, F, n, Jn, LWv):
    e = {}
    R = F.fx[F.isr]; oth = F.fx[~F.isr]; S = oth[:-1]
    rg = np.random.default_rng(2000 + n)
    W = Jn[:, F.wi]; U0 = np.zeros(len(Jn), complex); L = F.snap
    def rnd(V, s2, l):
        x = rg.normal(size=V.shape) * np.sqrt(s2[l])[:, None]
        return x * np.sqrt((V**2).sum(0) / (x**2).sum(0))
    Vw = rnd(F.V[0], F.s2[0], LWv)
    def sc(name, kw=0, vw=None):
        cols = [Jn[:, R], Jn[:, S]]; v = [.1**2]*len(R) + F.vs[:-1].tolist()
        if kw:
            cols.append(W @ (F.V[0] if vw is None else vw)[:, :kw].astype(np.float32)); v += [1.]*kw
        X = np.concatenate(cols, 1).astype(np.float32)
        e[name], _ = score2(M, L, n, X, np.diag(v), 0, U0)
    sc("stretch"); sc("warp 3", 3); sc("warp random", 3, vw=Vw)
    return e

if __name__ == "__main__":
    t0 = time.time(); M = prep(); M["U"] = M["U"]*0
    lab, J = setup(0)
    t, fx, wi, bi = rows(lab)
    LWv = np.array([int(t[i][-1]) for i in wi])
    out = {}
    for k in range(6):
        z = pickle.load(open(DD/("k%d%d_d0_%d.pkl" % (KW, KB, k)), "rb"))
        F = z["F"]
        for n in z["te"]:
            out[n] = score_one(M, F, n, J[n], LWv)
            print(IDS[n], "%.0fs" % (time.time()-t0),
                  {a: round(v, 4) for a, v in out[n].items()}, flush=True)
        pickle.dump(out, open(OUTF, "wb"))
    d = np.array([[out[n]["warp 3"]-out[n]["stretch"],
                   out[n]["warp random"]-out[n]["stretch"],
                   out[n]["warp 3"]-out[n]["warp random"]] for n in sorted(out)])
    print("\ncrystals scored", len(d))
    for i, nm in enumerate(("fitted fields over strain",
                            "random fields over strain",
                            "fitted over random")):
        print("%-30s mean %+.4f  median %+.4f  improved %d/%d"
              % (nm, d[:, i].mean(), np.median(d[:, i]), (d[:, i] > 0).sum(), len(d)))
