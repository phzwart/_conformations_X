"""Side test: two-model ensemble refinement of the four-atom system.

Each dataset is refined with one model, with two models at equal occupancy
(F = (F1 + F2) / 2, restraints on each copy at half weight, so that two
identical copies reproduce the one-model fit), with two models and a Gaussian
penalty on their difference, and in a perturbative form (mean model plus a
symmetric displacement +-delta, restraints on the mean, Gaussian prior on delta).
Cases: a static structure, one shear per dataset (no heterogeneity within a
crystal), and a 50/50 mixture of two conformers within each crystal, displaced
along the shear (soft) or along the rectangular bond mode (stiff).

Scores: the split delta = (x1 - x2) / 2 in internal coordinates, its share
along the shear, and the log-likelihood gain over one model on an independent
replicate dataset of the same crystal (fresh noise).
"""
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

import restraint_toy as T

N_DS = 200
TARGET = 3.0
W = 1.0
SPLIT = 0.10                      # A, half-separation of the two conformers in the mixture cases
SIG_DIFF = [0.30, 0.10, 0.03]     # A, prior sd on (x1 - x2) per coordinate
SIG_DELTA = 0.05                  # A, prior sd on delta in the perturbative form
SEED = 4242


def F_of(fw, x):
    return (fw.f[:, None] * np.exp(2j * np.pi * fw.S @ x.reshape(4, 2).T)).sum(1)


def I_mix(fw, xs):
    return np.abs(np.mean([F_of(fw, x) for x in xs], axis=0)) ** 2


def att(fw, b):
    return np.exp(-b * fw.s2 / 2)


def fit(kind, Iobs, sig, S, rng, sig_diff=None):
    ref, work, x_ref = S["ref"], S["work"], S["x_ref"]
    sw = np.sqrt(W)

    def data_res(I_model):
        return ((Iobs - I_model) / sig)[work]

    if kind == "one":
        fun = lambda p: np.r_[data_res(ref.I(p[:8]) * att(ref, p[8])), sw * T.restr_res(p[:8])]
        p0 = np.r_[x_ref, 0.0]
    elif kind in ("two", "two_pen"):
        def fun(p):
            x1, x2 = p[:8], p[8:16]
            # each copy carries half the restraint energy, so two identical copies reproduce the one-model fit
            r = [data_res(I_mix(ref, [x1, x2]) * att(ref, p[16])), sw / np.sqrt(2) * T.restr_res(x1), sw / np.sqrt(2) * T.restr_res(x2)]
            if kind == "two_pen":
                r.append((x1 - x2) / sig_diff)
            return np.concatenate(r)
        d = rng.normal(0, 0.02, 8)
        p0 = np.r_[x_ref + d, x_ref - d, 0.0]
    elif kind == "pert":
        def fun(p):
            xm, dl = p[:8], p[8:16]
            return np.concatenate([data_res(I_mix(ref, [xm + dl, xm - dl]) * att(ref, p[16])),
                                   sw * T.restr_res(xm), dl / SIG_DELTA])
        p0 = np.r_[x_ref, rng.normal(0, 0.02, 8), 0.0]
    best = None
    for t in range(3):
        start = p0 if t == 0 else p0 + np.r_[rng.normal(0, 0.02, len(p0) - 1), 0.0]
        r = least_squares(fun, start, method="trf", max_nfev=2000)
        if best is None or r.cost < best.cost:
            best = r
    p = best.x
    if kind == "one":
        xs, b = [p[:8]], p[8]
    elif kind == "pert":
        xs, b = [p[:8] + p[8:16], p[:8] - p[8:16]], p[16]
    else:
        xs, b = [p[:8], p[8:16]], p[16]
    return xs, b


def ll(Iobs, sig, S, xs, b):
    """log-likelihood (up to a constant) of a dataset on its working reflections"""
    ref, work = S["ref"], S["work"]
    I = I_mix(ref, xs) * att(ref, b)
    return -0.5 * np.sum(((Iobs - I) / sig)[work] ** 2)


def internal(v):
    v = v - T.RIGID @ (T.RIGID.T @ v)
    return np.array([m @ v for m in T.INTERNAL])


def truth(case, rng):
    if case == "static":
        return [T.x0]
    if case == "one shear per dataset":
        return [T.x0 + rng.normal(0, 0.055) * T.SHEAR]
    if case == "two conformers, shear":
        return [T.x0 + SPLIT * T.SHEAR, T.x0 - SPLIT * T.SHEAR]
    if case == "two conformers, bond mode":
        return [T.x0 + SPLIT * T.D_RECT, T.x0 - SPLIT * T.D_RECT]


CASES = ["static", "one shear per dataset", "two conformers, shear", "two conformers, bond mode"]
FITS = [("one", None), ("two", None)] + [("two_pen", s) for s in SIG_DIFF] + [("pert", None)]


def run(n=N_DS, seed=SEED, cases=CASES):
    S = T.setup("limited")
    sig = T.eta_for(S, TARGET) * S["shape"]
    rows = []
    for ci, case in enumerate(cases):
        rng = np.random.default_rng(seed + 1000 * CASES.index(case))
        for i in range(n):
            xt = truth(case, rng)
            Iclean = I_mix(S["true"], xt)
            Iobs = Iclean + rng.normal(size=len(sig)) * sig
            Irep = Iclean + rng.normal(size=len(sig)) * sig          # replicate dataset of the same crystal
            base = None
            for kind, sd in FITS:
                xs, b = fit(kind, Iobs, sig, S, rng, sd)
                delta = internal((xs[0] - xs[-1]) / 2)
                rec = dict(case=case, ds=i, fit=kind if sd is None else f"{kind} {sd}",
                           delta_rms=float(np.sqrt(np.mean(((xs[0] - xs[-1]) / 2) ** 2))),
                           shear_share=float(delta[0] ** 2 / max(delta @ delta, 1e-30)),
                           rect_share=float((internal(T.D_RECT) @ delta) ** 2 / max(delta @ delta, 1e-30)),
                           train_ll=ll(Iobs, sig, S, xs, b), test_ll=ll(Irep, sig, S, xs, b))
                rec.update({f"d{k}": delta[k] for k in range(5)})
                if kind == "one":
                    base = rec
                rec["train_gain"] = rec["train_ll"] - base["train_ll"]
                rec["test_gain"] = rec["test_ll"] - base["test_ll"]
                rows.append(rec)
    return pd.DataFrame(rows)


def split_modes(df):
    """leading direction of the second moment of delta across datasets, per case and fit"""
    out = []
    for (case, fitname), g in df.groupby(["case", "fit"]):
        D = g[[f"d{k}" for k in range(5)]].values
        M = D.T @ D / len(D)
        w, V = np.linalg.eigh(M)
        v = V[:, -1]
        out.append(dict(case=case, fit=fitname, lead_share=w[-1] / max(w.sum(), 1e-30),
                        lead_on_shear=v[0] ** 2, lead_on_rect=float((internal(T.D_RECT) @ v) ** 2)))
    return pd.DataFrame(out)
