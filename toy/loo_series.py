"""Honest evidence for one shared motion on the four-atom system.

Three ways to write the likelihood of a crystal series in which every crystal is
the ground state displaced by its own amount along one direction:

  exact    the intensity likelihood integrated over that amount by quadrature,
           with the structure factors evaluated where the amount puts them
  linear   the intensity taken as linear in the amount, so the integral closes
  Stein    the linear form with the curvature term that Stein's lemma supplies
           for the mean of a function of a Gaussian draw

The linear form drops the curvature of intensity in displacement and charges it
to the spread, which raises both the spread and the apparent evidence. The
curvature term removes the first part. Leave-one-out removes the second: each
crystal in turn is held out, the two parameters are fitted on the rest, and the
held-out crystal is scored with the exact likelihood.

    python toy/loo_series.py        # tables in toy/results/loo_*.csv
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize

import restraint_toy as T

OUT = Path(__file__).resolve().parent / "results"
N_CRYSTALS = 200
TARGET = 3.0
TRUE = (0.0, 0.055)
SEED = 4242
NODE, WT = np.polynomial.hermite_e.hermegauss(81)
WT = WT / WT.sum()


def setup():
    S = T.setup("limited")
    sig = T.eta_for(S, TARGET) * S["shape"]
    w = S["work"]
    d = T.SHEAR
    x0, ref = S["x_ref"], S["ref"]
    h = 1e-3
    I0 = ref.I(x0)[w]
    g = ref.J(x0)[w] @ d                                   # first derivative along the direction
    curv = (ref.I(x0 + h*d)[w] - 2*I0 + ref.I(x0 - h*d)[w]) / h**2    # second derivative
    return dict(S=S, sig=sig[w], w=w, d=d, x0=x0, ref=ref, I0=I0, g=g, curv=curv)


def simulate(E, amp, n, seed):
    rng = np.random.default_rng(seed)
    return np.array([E["S"]["true"].I(T.x0 + (rng.normal(0, amp) if amp > 0 else 0.0) * E["d"])[E["w"]]
                     + rng.normal(size=E["w"].sum()) * E["sig"] for _ in range(n)])


def logp_exact(E, Y, m, s):
    """per-crystal log marginal, integrating the displacement out by quadrature"""
    a = m + s * NODE if s > 0 else np.array([m])
    wt = WT if s > 0 else np.array([1.0])
    Ia = np.array([E["ref"].I(E["x0"] + ai * E["d"])[E["w"]] for ai in a])
    lg = -0.5 * (((Y[:, None, :] - Ia[None, :, :]) / E["sig"]) ** 2).sum(-1)
    M = lg.max(1, keepdims=True)
    return M[:, 0] + np.log((np.exp(lg - M) * wt).sum(1))


def logp_gauss(E, Y, m, s, stein):
    """per-crystal log marginal with the intensity linear in the displacement;
       with stein, the mean carries the curvature term that a Gaussian draw implies"""
    mean = E["I0"] + m * E["g"] + (0.5 * s**2 * E["curv"] if stein else 0.0)
    C = np.diag(E["sig"] ** 2) + (s ** 2) * np.outer(E["g"], E["g"])
    Ci = np.linalg.inv(C)
    _, ld = np.linalg.slogdet(C)
    r = Y - mean
    return -0.5 * (ld + np.einsum('ij,jk,ik->i', r, Ci, r))


def fit(E, Y, kind, free_spread=True, start=None):
    """maximum likelihood of the offset, and of the spread when it is free"""
    f = (lambda p: -logp_exact(E, Y, p[0], abs(p[1])).sum()) if kind == "exact" else \
        (lambda p: -logp_gauss(E, Y, p[0], abs(p[1]), kind == "stein").sum())
    if not free_spread:
        g1 = lambda p: f([p[0], 0.0])
        starts = [[start[0]]] if start else [[0.0], [0.03]]
        best = min((minimize(g1, m0, method="Nelder-Mead", options=dict(xatol=1e-7, fatol=1e-7))
                    for m0 in starts), key=lambda r: r.fun)
        return float(best.x[0]), 0.0
    starts = [list(start)] if start else [[m0, s0] for m0 in (0.0, 0.03) for s0 in (0.01, 0.06, 0.12)]
    best = min((minimize(f, p0, method="Nelder-Mead", options=dict(xatol=1e-7, fatol=1e-7, maxiter=4000))
                for p0 in starts), key=lambda r: r.fun)
    return float(best.x[0]), float(abs(best.x[1]))


def loo_evidence(E, Y, kind):
    """hold out each crystal, fit on the rest, score the held-out one exactly"""
    keep = np.ones(len(Y), bool)
    gain = np.empty(len(Y))
    warm1 = fit(E, Y, kind)
    warm0 = fit(E, Y, kind, free_spread=False)
    for i in range(len(Y)):
        keep[i] = False
        m1, s1 = fit(E, Y[keep], kind, start=warm1)
        m0, _ = fit(E, Y[keep], kind, free_spread=False, start=warm0)
        keep[i] = True
        gain[i] = logp_exact(E, Y[i:i+1], m1, s1)[0] - logp_exact(E, Y[i:i+1], m0, 0.0)[0]
    return gain


def run():
    E = setup()
    rows, per = [], {}
    for amp in TRUE:
        Y = simulate(E, amp, N_CRYSTALS, SEED + int(amp * 1000))
        for kind in ("linear", "stein", "exact"):
            m1, s1 = fit(E, Y, kind)
            m0, _ = fit(E, Y, kind, free_spread=False)
            f1 = logp_exact(E, Y, m1, s1).sum() if kind == "exact" else logp_gauss(E, Y, m1, s1, kind == "stein").sum()
            f0 = logp_exact(E, Y, m0, 0.0).sum() if kind == "exact" else logp_gauss(E, Y, m0, 0.0, kind == "stein").sum()
            g = loo_evidence(E, Y, kind) if kind != "exact" else None
            rows.append(dict(true_spread=amp, likelihood=kind, fitted_spread=s1, offset=m1,
                             in_sample_LR=2 * (f1 - f0),
                             loo_LR=(2 * g.sum() if g is not None else np.nan),
                             loo_se=(2 * g.std(ddof=1) * np.sqrt(len(g)) if g is not None else np.nan)))
            if g is not None:
                per[(amp, kind)] = g
            print(f"true {amp:5.3f}  {kind:7s} spread {s1:.4f} A  in-sample LR {2*(f1-f0):8.2f}"
                  + (f"   leave-one-out LR {2*g.sum():8.2f} +- {2*g.std(ddof=1)*np.sqrt(len(g)):.2f}" if g is not None else ""))
    df = pd.DataFrame(rows)
    OUT.mkdir(exist_ok=True)
    df.to_csv(OUT / "loo_series.csv", index=False)
    return df


if __name__ == "__main__":
    run()
