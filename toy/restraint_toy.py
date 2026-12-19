"""Four-atom restraint toy (Figure 1, Section 5.1, Appendix C).

Four point atoms on a 1.5 A square, restrained by bonds (sigma 0.02 A) and diagonals (sigma 0.20 A).
Datasets carry a planted displacement along a direction d; intensities of the 2D molecular transform
carry heteroscedastic Gaussian noise. Two analyses of the same datasets are compared:

  refined arm   each dataset refined independently (intensities + w * restraints), then PCA of the models
  data arm      PCA of the sigma-whitened intensity residuals against the reference (the maximum-likelihood
                rank-1 fit under the Gaussian intensity model)

Both arms start from the same misspecified reference (0.05 A rms offset, form-factor B off by 3 A^2) and see
the same working reflections; a fixed free set chooses the restraint weight.

Experiments
  thresholds    isotropic-noise split-half and PC1-fraction thresholds, fixed before any planted run
  null          no planted signal: false detections of each arm
  weights       restraint weight sweep and free-likelihood choice, recovery against mean I/sigma(I)
  directions    planted direction swept over restraint eigenvectors and random internal directions

    python toy/restraint_toy.py            # all experiments, tables in toy/results/, figure in figures/
"""
from pathlib import Path
import json

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"

# ---------------------------------------------------------------- geometry and restraints
A_SIDE = 1.5
X0 = np.array([[-A_SIDE / 2, -A_SIDE / 2], [A_SIDE / 2, -A_SIDE / 2], [A_SIDE / 2, A_SIDE / 2], [-A_SIDE / 2, A_SIDE / 2]])
x0 = X0.ravel()
BONDS = [(0, 1), (1, 2), (2, 3), (3, 0)]
DIAGS = [(0, 2), (1, 3)]
PAIRS = BONDS + DIAGS
SIGS = np.array([0.02] * 4 + [0.20] * 2)
IDEAL = np.array([np.linalg.norm(X0[i] - X0[j]) for i, j in PAIRS])


def restr_res(x):
    X = x.reshape(4, 2)
    return np.array([(np.linalg.norm(X[i] - X[j]) - d0) / s for (i, j), d0, s in zip(PAIRS, IDEAL, SIGS)])


def restr_jac(x):
    X = x.reshape(4, 2)
    J = np.zeros((6, 8))
    for r, ((i, j), s) in enumerate(zip(PAIRS, SIGS)):
        u = X[i] - X[j]
        u = u / np.linalg.norm(u) / s
        J[r, 2 * i:2 * i + 2] = u
        J[r, 2 * j:2 * j + 2] = -u
    return J


H_R = restr_jac(x0).T @ restr_jac(x0)          # restraint Hessian at the ideal square (= elastic-network Hessian)


def restraint_cost(v):
    """v'Hv for a unit vector, from two restraint-gradient calls (finite-difference Hessian-vector product)."""
    g = lambda x: restr_jac(x).T @ restr_res(x)
    eps = 1e-5
    return float(v @ (g(x0 + eps * v) - g(x0 - eps * v)) / (2 * eps))


def unit(v):
    v = v - np.tile(v.reshape(4, 2).mean(0), 4)
    return v / np.linalg.norm(v)


SGN = np.sign(X0)
D_RECT = unit(np.column_stack([SGN[:, 0], -SGN[:, 1]]).ravel())
ROT = unit(np.column_stack([-X0[:, 1], X0[:, 0]]).ravel())
_ev, _V = np.linalg.eigh(H_R)
INTERNAL = [unit(_V[:, k]) for k in np.where(_ev > 1e-8 * _ev.max())[0]]   # 5 internal modes, softest first
SHEAR = INTERNAL[0]
RIGID = np.linalg.qr(np.column_stack([np.tile([1.0, 0.0], 4), np.tile([0.0, 1.0], 4), ROT]))[0]


# ---------------------------------------------------------------- forward model
class Forward:
    """2D molecular transform on a 6 A grid to d_min, Gaussian form factor with B."""

    def __init__(self, dmin, B, L=6.0):
        hk = [(h, k) for h in range(-12, 13) for k in range(-12, 13)
              if (h > 0 or (h == 0 and k > 0)) and np.hypot(h, k) / L <= 1 / dmin]
        self.S = np.array(hk, float) / L
        self.s2 = (self.S ** 2).sum(1)
        self.set_B(B)

    def set_B(self, B):
        self.B = B
        self.f = 6.0 * np.exp(-B * self.s2 / 4)
        return self

    def I(self, x):
        F = (self.f[:, None] * np.exp(2j * np.pi * self.S @ x.reshape(4, 2).T)).sum(1)
        return np.abs(F) ** 2

    def J(self, x):
        E = self.f[:, None] * np.exp(2j * np.pi * self.S @ x.reshape(4, 2).T)
        F = E.sum(1)
        J = np.zeros((len(self.S), 8))
        for j in range(4):
            dF = 2j * np.pi * E[:, j][:, None] * self.S
            J[:, 2 * j:2 * j + 2] = 2 * np.real(np.conj(F)[:, None] * dF)
        return J


CONFIGS = {
    "resolved": dict(dmin=1.0, B=10.0),      # 1.0 A: all coordinates determined by the data
    "limited": dict(dmin=2.0, B=20.0),       # 2.0 A: atoms 1.5 A apart are not resolved
}
REF_OFFSET = 0.02      # A rms, reference coordinate error shared by both arms
REF_DB = 3.0           # A^2, reference form-factor error shared by both arms
AMP = 0.06             # A rms, planted amplitude
N = 200                # datasets per condition
REPS = 5
FREE_FRAC = 0.10
W_GRID = [0.0, 0.1, 0.3, 1.0, 3.0, 10.0]


def setup(cfg_name):
    cfg = CONFIGS[cfg_name]
    true = Forward(cfg["dmin"], cfg["B"])
    ref = Forward(cfg["dmin"], cfg["B"] + REF_DB)
    rng = np.random.default_rng(7)
    off = rng.normal(size=8)
    off -= RIGID @ (RIGID.T @ off)              # internal offset only
    x_ref = x0 + REF_OFFSET * off / np.sqrt(np.mean(off ** 2))
    m = len(true.S)
    free = np.zeros(m, bool)
    free[np.random.default_rng(11).choice(m, max(1, int(round(FREE_FRAC * m))), replace=False)] = True
    I0 = true.I(x0)
    shape = np.sqrt(I0.mean() * I0) + 0.05 * I0.mean()     # sigma(I) proportional to sqrt(I) plus a floor
    return dict(name=cfg_name, true=true, ref=ref, x_ref=x_ref, free=free, work=~free, I0=I0, shape=shape)


def eta_for(S, target):
    """noise scale giving a mean I/sigma(I) of `target` over the working reflections"""
    return float(np.mean(S["I0"][S["work"]] / S["shape"][S["work"]]) / target)


# ---------------------------------------------------------------- analyses
def pc1(Y):
    Yc = Y - Y.mean(0)
    _, s, Vt = np.linalg.svd(Yc, full_matrices=False)
    return Vt[0], float(s[0] ** 2 / np.sum(s ** 2))


def split_half_cos(Y, rng):
    idx = rng.permutation(len(Y))
    a, _ = pc1(Y[idx[: len(Y) // 2]])
    b, _ = pc1(Y[idx[len(Y) // 2:]])
    return float(abs(a @ b) / (np.linalg.norm(a) * np.linalg.norm(b)))


def kabsch(Y, ref):
    out = np.empty_like(Y)
    R0c = ref.reshape(4, 2) - ref.reshape(4, 2).mean(0)
    for n, y in enumerate(Y):
        Pc = y.reshape(4, 2) - y.reshape(4, 2).mean(0)
        U, _, Vt = np.linalg.svd(Pc.T @ R0c)
        D = np.diag([1, np.sign(np.linalg.det(U @ Vt))])
        out[n] = (Pc @ (U @ D @ Vt)).ravel()
    return out


def to_basis(Y, B):
    """coordinates of rows of Y in an orthonormal basis B (8 x p)"""
    return Y @ B


BASIS_RAW = np.linalg.qr(np.eye(8) - RIGID[:, :2] @ RIGID[:, :2].T)[0][:, :6]     # translation-free (6-dim)
BASIS_SUP = np.linalg.qr(np.eye(8) - RIGID @ RIGID.T)[0][:, :5]                   # internal (5-dim)


def isotropic_thresholds(p, n=N, sims=4000, seed=123):
    rng = np.random.default_rng(seed)
    cs, fr = [], []
    for _ in range(sims):
        Y = rng.normal(size=(n, p))
        cs.append(split_half_cos(Y, rng))
        fr.append(pc1(Y)[1])
    return dict(cos95=float(np.quantile(cs, 0.95)), frac95=float(np.quantile(fr, 0.95)))


def refine(fun, jac, start, m_work, rng, tries=4):
    """Levenberg-Marquardt from the reference; if the data misfit is gross (chi2 per working reflection > 2),
    restart from perturbed copies of the reference and keep the best total objective."""
    best = least_squares(fun, start, jac=jac, method="lm", x_scale=np.r_[np.full(8, 0.05), 1.0], max_nfev=400)
    k = 0
    while np.sum(best.fun[:m_work] ** 2) / m_work > 2.0 and k < tries:
        r = least_squares(fun, start + np.append(rng.normal(0, 0.05, 8), 0.0)[: len(start)], jac=jac, method="lm", x_scale=np.r_[np.full(8, 0.05), 1.0], max_nfev=400)
        if r.cost < best.cost:
            best = r
        k += 1
    return best.x


def simulate(S, d, amp, eta, w_list, seed):
    """One condition: N datasets, refined at each weight in w_list, plus the data arm."""
    rng = np.random.default_rng(seed)
    true, ref, x_ref, work, free = S["true"], S["ref"], S["x_ref"], S["work"], S["free"]
    sig = eta * S["shape"]
    an = rng.normal(0, amp, N)
    Iclean = np.array([true.I(x0 + a * d) for a in an])
    Iobs = Iclean + rng.normal(0, 1, (N, len(sig))) * sig
    res = {"clean": (Iclean / sig)[:, work]}
    # data arm: whitened residuals on the working set
    R = ((Iobs - ref.I(x_ref)) / sig)[:, work]
    u, frac_d = pc1(R)
    res["data"] = dict(v_I=u, frac=frac_d, Y=R)
    rng_fit = np.random.default_rng(seed + 99991)
    for w in w_list:
        X = np.empty((N, 8))
        free_ll = 0.0
        sw = np.sqrt(w)
        att = lambda b: np.exp(-b * ref.s2 / 2)          # overall B correction refined per dataset
        for n in range(N):
            fun = lambda p: np.concatenate([((Iobs[n] - ref.I(p[:8]) * att(p[8])) / sig)[work], sw * restr_res(p[:8])])
            def jac(p):
                a_ = att(p[8])
                Jx = -(ref.J(p[:8]) * a_[:, None]) / sig[:, None]
                Jb = (ref.I(p[:8]) * a_ * ref.s2 / 2 / sig)[:, None]
                top = np.hstack([Jx, Jb])[work]
                bot = np.hstack([sw * restr_jac(p[:8]), np.zeros((6, 1))])
                return np.vstack([top, bot])
            p = refine(fun, jac, np.append(x_ref, 0.0), int(work.sum()), rng_fit)
            X[n] = p[:8]
            Bcorr = p[8]
            free_ll += -0.5 * np.sum(((Iobs[n] - ref.I(X[n]) * att(Bcorr)) / sig)[free] ** 2)
        res[w] = dict(X=X, free_ll=free_ll / N)
    return res, an, sig


def evaluate(S, d, sig, an, res, w, rng, thr):
    """Metrics for the refined arm at weight w and for the data arm."""
    ref, x_ref, work = S["ref"], S["x_ref"], S["work"]
    # planted intensity subspace: leading two directions of the noiseless planted changes (linear and quadratic in a)
    C = res["clean"] - res["clean"].mean(0)
    T = np.linalg.svd(C, full_matrices=False)[2][:2].T if np.linalg.norm(C) > 0 else None
    proj = lambda v: float(np.linalg.norm(T.T @ v) / np.linalg.norm(v)) if T is not None else np.nan
    X = res[w]["X"]
    Xc = X - np.tile(X.reshape(N, 4, 2).mean(1), (1, 4)).reshape(N, 8)
    Yraw = to_basis(Xc, BASIS_RAW)
    Ysup = to_basis(kabsch(X, x0), BASIS_SUP)
    v_raw = BASIS_RAW @ pc1(Yraw)[0]
    v_sup = BASIS_SUP @ pc1(Ysup)[0]
    xbar = X.mean(0)
    g = (ref.J(xbar) @ v_raw / sig)[work]
    out = dict(
        ref_data_cos=proj(g),
        ref_coord_cos=float(abs(v_sup @ d)) if np.linalg.norm(d) > 0 else np.nan,
        ref_rot_cos=float(abs(v_raw @ ROT)),
        ref_shear_cos=float(abs(v_sup @ SHEAR)),
        ref_cost=restraint_cost(unit(v_sup)),
        ref_frac=pc1(Ysup)[1],
        ref_split=split_half_cos(Ysup, rng),
        ref_frac_raw=pc1(Yraw)[1],
        ref_split_raw=split_half_cos(Yraw, rng),
        free_ll=res[w]["free_ll"],
        shrink=float(np.polyfit(an, Xc @ d, 1)[0]) if np.linalg.norm(d) > 0 and np.std(an) > 0 else np.nan,
    )
    out["ref_detect"] = bool(out["ref_split"] > thr["sup"]["cos95"] and out["ref_frac"] > thr["sup"]["frac95"])
    out["ref_detect_raw"] = bool(out["ref_split_raw"] > thr["raw"]["cos95"] and out["ref_frac_raw"] > thr["raw"]["frac95"])
    D = res["data"]
    Jw = (ref.J(x_ref) / sig[:, None])[work]
    v_dc = np.linalg.lstsq(Jw @ BASIS_SUP, D["v_I"], rcond=1e-3)[0]
    v_dc = unit(BASIS_SUP @ v_dc)
    out.update(
        dat_data_cos=proj(D["v_I"]),
        dat_coord_cos=float(abs(v_dc @ d)) if np.linalg.norm(d) > 0 else np.nan,
        dat_cost=restraint_cost(v_dc),
        dat_frac=D["frac"],
        dat_split=split_half_cos(D["Y"], rng),
    )
    out["dat_detect"] = bool(out["dat_split"] > thr["data"]["cos95"] and out["dat_frac"] > thr["data"]["frac95"])
    if np.linalg.norm(d) > 0:
        alpha = float(d @ Jw.T @ Jw @ d)
        lam = float(d @ H_R @ d)
        out.update(alpha=alpha, lam=lam, kept=alpha / (alpha + w * lam) if alpha + w * lam > 0 else np.nan)
    return out


def thresholds_for(S):
    p_data = int(S["work"].sum())
    return dict(raw=isotropic_thresholds(6), sup=isotropic_thresholds(5), data=isotropic_thresholds(p_data))


# ---------------------------------------------------------------- experiments
TARGETS = [100, 30, 10, 5, 3, 2, 1.5, 1, 0.7]      # mean I/sigma(I) on working reflections
DIR_TARGETS = [10, 3, 1]
N_RANDOM_DIRS = 20


def random_internal_dirs(k=N_RANDOM_DIRS, seed=2027):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(k):
        v = rng.normal(size=8)
        v -= RIGID @ (RIGID.T @ v)
        out.append(unit(v))
    return out


def run_weights(cfg, outdir, log=print):
    """Weight sweep for the planted rectangle and for the null, at every noise level."""
    S = setup(cfg)
    thr = thresholds_for(S)
    (outdir / f"thresholds_{cfg}.json").write_text(json.dumps(thr, indent=1))
    rows = []
    for ti, target in enumerate(TARGETS):
        eta = eta_for(S, target)
        for kind, amp in (("planted", AMP), ("null", 0.0)):
            for r in range(REPS):
                seed = 10_000 * (kind == "null") + 100 * ti + r
                res, an, sig = simulate(S, D_RECT, amp, eta, W_GRID, seed)
                for w in W_GRID:
                    e = evaluate(S, D_RECT if amp > 0 else 0 * D_RECT, sig, an, res, w, np.random.default_rng(seed + 7), thr)
                    rows.append(dict(cfg=cfg, kind=kind, target=target, rep=r, w=w, **e))
        log(f"{cfg} weights: I/sigma {target} done")
        pd.DataFrame(rows).to_csv(outdir / f"weights_{cfg}.csv", index=False)
    return pd.DataFrame(rows)


def cv_weight(dfw):
    """Restraint weight with the best mean free log-likelihood, per noise level (planted runs)."""
    g = dfw[dfw.kind == "planted"].groupby(["target", "w"]).free_ll.mean().reset_index()
    return {t: float(sub.loc[sub.free_ll.idxmax(), "w"]) for t, sub in g.groupby("target")}


def run_directions(cfg, outdir, wstar, log=print):
    S = setup(cfg)
    thr = json.loads((outdir / f"thresholds_{cfg}.json").read_text())
    dirs = [("eig%d" % k, v) for k, v in enumerate(INTERNAL)] + [("rand%02d" % k, v) for k, v in enumerate(random_internal_dirs())]
    rows = []
    for ti, target in enumerate(DIR_TARGETS):
        eta = eta_for(S, target)
        w = wstar[target]
        for di, (name, d) in enumerate(dirs):
            for r in range(REPS):
                seed = 50_000 + 1000 * ti + 10 * di + r
                res, an, sig = simulate(S, d, AMP, eta, [w], seed)
                e = evaluate(S, d, sig, an, res, w, np.random.default_rng(seed + 7), thr)
                rows.append(dict(cfg=cfg, target=target, w=w, dir=name, rep=r, **e))
        log(f"{cfg} directions: I/sigma {target} done (w = {w})")
        pd.DataFrame(rows).to_csv(outdir / f"directions_{cfg}.csv", index=False)
    return pd.DataFrame(rows)


def run_all(cfg, outdir):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    dfw = run_weights(cfg, outdir)
    wstar = cv_weight(dfw)
    (outdir / f"wstar_{cfg}.json").write_text(json.dumps({str(k): v for k, v in wstar.items()}))
    for t in DIR_TARGETS:
        wstar.setdefault(t, 1.0)
    run_directions(cfg, outdir, wstar)


if __name__ == "__main__":
    import sys
    cfgs = sys.argv[1:] or list(CONFIGS)
    for c in cfgs:
        run_all(c, OUT)
