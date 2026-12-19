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
  fixed         one condition (2.0 A, mean I/sigma 3, nominal weight): refined repeats, posterior MCMC, posterior
                Hessian, sandwich and restraints-only ensembles compared; planted directions swept (Figure 1)

    python toy/restraint_toy.py            # fixed condition (Figure 1), tables in toy/results/
    python toy/restraint_toy.py --sweeps   # also the noise-level and weight sweeps (Appendix C)
    python toy/figure.py                   # numbers of Section 5.1 and figures/toy_restraint_modes.png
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
    res = {"clean": (Iclean / sig)[:, work], "Iobs": Iobs}
    # data arm: whitened residuals on the working set
    R = ((Iobs - ref.I(x_ref)) / sig)[:, work]
    u, frac_d = pc1(R)
    res["data"] = dict(v_I=u, frac=frac_d, Y=R)
    rng_fit = np.random.default_rng(seed + 99991)
    for w in w_list:
        X = np.empty((N, 8))
        Bn = np.empty(N)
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
            Bn[n] = Bcorr
            free_ll += -0.5 * np.sum(((Iobs[n] - ref.I(X[n]) * att(Bcorr)) / sig)[free] ** 2)
        res[w] = dict(X=X, B=Bn, free_ll=free_ll / N)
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
        ref_data_cos_sup=proj((ref.J(x0) @ v_sup / sig)[work]),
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


# ---------------------------------------------------------------- sampling: posterior MCMC and restraints-only control
N_STEPS, BURN, THIN = 30_000, 5_000, 10


def metropolis(logp, start, prop_cov, n_steps, rng):
    L = np.linalg.cholesky(prop_cov * 2.38 ** 2 / len(start))
    x, lp = start.copy(), logp(start)
    out, acc = [], 0
    for k in range(n_steps):
        y = x + L @ rng.normal(size=len(x))
        ly = logp(y)
        if np.log(rng.uniform()) < ly - lp:
            x, lp = y, ly
            acc += 1
        if k >= BURN and (k - BURN) % THIN == 0:
            out.append(x.copy())
    return np.array(out), acc / n_steps


def restraint_logp(w):
    return lambda x: -0.5 * w * np.sum(restr_res(x) ** 2)


def posterior_logp(ref, Iobs, sig, work, w, att):
    return lambda x: -0.5 * np.sum(((Iobs - ref.I(x) * att) / sig)[work] ** 2) - 0.5 * w * np.sum(restr_res(x) ** 2)


def ridge_cov(Hm):
    """proposal covariance: inverse curvature with the rigid-body directions given a unit-scale step"""
    P = RIGID @ RIGID.T
    return np.linalg.inv(Hm + (np.trace(Hm) / 8 + 1e-9) * 1e-3 * np.eye(8) + 1e2 * P) + 1e-4 * P


def lead_modes(Xs, k=2):
    Y = to_basis(kabsch(Xs, x0), BASIS_SUP)
    Y = Y - Y.mean(0)
    _, s, Vt = np.linalg.svd(Y, full_matrices=False)
    return BASIS_SUP @ Vt[:k].T, s[:k] ** 2 / np.sum(s ** 2)


def subspace_overlap(U, V):
    """mean squared cosine of the principal angles between two k-dim subspaces"""
    c = np.linalg.svd(U.T @ V, compute_uv=False)
    return float(np.mean(c ** 2))


def data_share(v, S, sig, w):
    Jw = (S["ref"].J(S["x_ref"]) / sig[:, None])[S["work"]]
    a, lam = float(v @ Jw.T @ Jw @ v), float(v @ H_R @ v)
    return a / (a + w * lam) if a + w * lam > 0 else np.nan


# ---------------------------------------------------------------- one condition: ensembles compared (Figure 1)
FIXED = dict(cfg="limited", target=3.0, w=1.0)


def _ens_cov(X):
    Y = to_basis(kabsch(X, x0), BASIS_SUP)
    Y = Y - Y.mean(0)
    return Y.T @ Y / (len(Y) - 1)


def covariance_overlap(C1, C2):
    """Hess (2002) covariance overlap after trace normalisation: 1 for identical shapes"""
    from scipy.linalg import sqrtm
    C1 = C1 / np.trace(C1)
    C2 = C2 / np.trace(C2)
    r1 = sqrtm(C1)
    d = np.trace(C1 + C2 - 2 * np.real(sqrtm(r1 @ C2 @ r1)))
    return float(1 - np.sqrt(max(d, 0) / 2))


def run_fixed(outdir, log=print):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    S = setup(FIXED["cfg"])
    eta, W, work, B5 = eta_for(S, FIXED["target"]), FIXED["w"], S["work"], BASIS_SUP
    res0, _, sig = simulate(S, D_RECT, 0.0, eta, [W], seed=424242)
    res1, _, _ = simulate(S, D_RECT, AMP, eta, [W], seed=525252)
    C = {"refined, noise resampled": _ens_cov(res0[W]["X"])}
    posts, laps, accs = [], [], []
    for n in range(5):
        p0 = res0[W]["X"][n]
        att = np.exp(-res0[W]["B"][n] * S["ref"].s2 / 2)
        Jw = (S["ref"].J(p0) * att[:, None] / sig[:, None])[work]
        Hpost = Jw.T @ Jw + W * H_R
        Xp, acc = metropolis(posterior_logp(S["ref"], res0["Iobs"][n], sig, work, W, att), p0, ridge_cov(Hpost), 60_000,
                             np.random.default_rng(900 + n))
        posts.append(_ens_cov(Xp)); accs.append(acc); laps.append(np.linalg.inv(B5.T @ Hpost @ B5))
        if n == 0:
            A_int = B5.T @ Jw.T @ Jw @ B5
    C["posterior MCMC"] = np.mean(posts, 0)
    C["Hessian (Laplace)"] = np.mean(laps, 0)
    H_int = B5.T @ H_R @ B5
    Minv = np.linalg.inv(A_int + W * H_int)
    C["Hessian sandwich"] = Minv @ A_int @ Minv
    C["restraints only"] = np.linalg.inv(W * H_int)
    names = list(C)
    M = pd.DataFrame([[covariance_overlap(C[a], C[b]) for b in names] for a in names], index=names, columns=names)
    rows = []
    for k, Ck in list(C.items()) + [("refined, planted change", _ens_cov(res1[W]["X"]))]:
        ev, V = np.linalg.eigh(Ck)
        v = B5 @ V[:, -1]
        shares = [float((B5.T @ u) @ Ck @ (B5.T @ u) / np.trace(Ck)) for u in INTERNAL]
        rows.append(dict(ensemble=k, lead_var=float(ev[-1] / ev.sum()), cos_shear=abs(v @ SHEAR), cos_planted=abs(v @ D_RECT),
                         **{f"var_mode{j}": x for j, x in enumerate(shares)}))
    T = pd.DataFrame(rows).set_index("ensemble")
    curv = pd.DataFrame([dict(mode=j, data=float(u @ (B5 @ A_int @ B5.T) @ u), restraint=float(W * u @ H_R @ u)) for j, u in enumerate(INTERNAL)])
    M.to_csv(outdir / "fixed_overlap.csv"); T.to_csv(outdir / "fixed_modes.csv"); curv.to_csv(outdir / "fixed_curvature.csv", index=False)
    log(f"MCMC acceptance {np.round(accs, 2)}")
    thr = thresholds_for(S)
    dirs = [("eig%d" % k, v) for k, v in enumerate(INTERNAL)] + [("rand%02d" % k, v) for k, v in enumerate(random_internal_dirs())]
    rows = []
    for di, (name, d) in enumerate(dirs):
        for r in range(REPS):
            seed = 80_000 + 10 * di + r
            res, an, sg = simulate(S, d, AMP, eta, [W], seed)
            rows.append(dict(dir=name, rep=r, **evaluate(S, d, sg, an, res, W, np.random.default_rng(seed + 7), thr)))
    pd.DataFrame(rows).to_csv(outdir / "fixed_directions.csv", index=False)
    log("fixed condition done")



def run_fixed_null(outdir, reps=20, log=print):
    """False positives at the fixed condition: replicates of 200 noise draws of one unchanged structure."""
    outdir = Path(outdir)
    S = setup(FIXED["cfg"])
    eta, W = eta_for(S, FIXED["target"]), FIXED["w"]
    thr = thresholds_for(S)
    rows = []
    for r in range(reps):
        seed = 90_000 + r
        res, an, sg = simulate(S, D_RECT, 0.0, eta, [W], seed)
        e = evaluate(S, 0 * D_RECT, sg, an, res, W, np.random.default_rng(seed + 7), thr)
        rows.append(dict(rep=r, **{k: e[k] for k in ("ref_split", "ref_frac", "ref_detect", "ref_shear_cos", "ref_cost",
                                                     "dat_split", "dat_frac", "dat_detect")}))
    df = pd.DataFrame(rows)
    df.to_csv(outdir / "fixed_null.csv", index=False)
    (outdir / "fixed_thresholds.json").write_text(json.dumps(thr, indent=1))
    log(f"null at the fixed condition: refined detected {int(df.ref_detect.sum())}/{reps}, intensities {int(df.dat_detect.sum())}/{reps}")
    return df



def run_fixed_soft(outdir, amps=(0.0, 0.02, 0.04, 0.06), reps=20, log=print):
    """A change consistent with the restraints: planted along the shear, against no change, at the fixed condition."""
    outdir = Path(outdir)
    S = setup(FIXED["cfg"])
    eta, W = eta_for(S, FIXED["target"]), FIXED["w"]
    thr = thresholds_for(S)
    rows = []
    for amp in amps:
        for r in range(reps):
            seed = 95_000 + int(amp * 1000) * 100 + r
            res, an, sg = simulate(S, SHEAR, amp, eta, [W], seed)
            Xs = kabsch(res[W]["X"], x0)
            e = evaluate(S, SHEAR if amp > 0 else 0 * SHEAR, sg, an, res, W, np.random.default_rng(seed + 7), thr)
            rows.append(dict(amp=amp, rep=r, ref_sd_shear=float(((Xs - Xs.mean(0)) @ SHEAR).std()), ref_shear_cos=e["ref_shear_cos"],
                             ref_detect=e["ref_detect"], dat_detect=e["dat_detect"], dat_split=e["dat_split"], dat_frac=e["dat_frac"],
                             dat_rec=e["dat_data_cos"]))
    df = pd.DataFrame(rows)
    df.to_csv(outdir / "fixed_soft.csv", index=False)
    log("planted shear: " + ", ".join(f"{a}: refined {int(d.ref_detect.sum())}/{reps}, intensities {int(d.dat_detect.sum())}/{reps}" for a, d in df.groupby("amp")))
    return df



# ---------------------------------------------------------------- Figure 1: one structure, many datasets
FIG1 = dict(cfg="limited", target=3.0, w=1.0, n=100, grid=64)


def null_band(n, p, sims=2000, seed=321):
    """95th percentile of each normalised singular value for n x p isotropic Gaussian noise (column-centred)"""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(sims):
        Y = rng.normal(size=(n, p))
        s = np.linalg.svd(Y - Y.mean(0), compute_uv=False)
        out.append(s ** 2 / np.sum(s ** 2))
    out = np.array(out)
    return np.quantile(out, 0.95, axis=0), np.quantile(out, 0.5, axis=0)


def synth_maps(coef, S, F_ref_phase, grid):
    """real-space maps from half-plane coefficients (Friedel mates implied) on a 6 A periodic grid"""
    L = 6.0
    u = (np.arange(grid) / grid - 0.5) * L
    Xg, Yg = np.meshgrid(u, u, indexing="ij")
    hk = S["ref"].S[S["work"]]
    ph = 2 * np.pi * (np.einsum("k,ij->kij", hk[:, 0], Xg) + np.einsum("k,ij->kij", hk[:, 1], Yg))
    basis = np.cos(ph - F_ref_phase[:, None, None])                      # (m, g, g)
    return 2 * np.tensordot(coef, basis, axes=(1, 0)), u


def run_fig1(outdir, log=print):
    """One unchanged structure, n noisy datasets: each refined (restraints), and sigma-weighted difference maps."""
    global N
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    N_saved, N = N, FIG1["n"]
    try:
        S = setup(FIG1["cfg"])
        eta, W, work = eta_for(S, FIG1["target"]), FIG1["w"], S["work"]
        res, _, sig = simulate(S, SHEAR, 0.0, eta, [W], seed=777)
        X = res[W]["X"]
        Xs = kabsch(X, x0)
        Y = to_basis(Xs, BASIS_SUP)
        Yc = Y - Y.mean(0)
        _, s_c, Vt_c = np.linalg.svd(Yc, full_matrices=False)
        frac_c = s_c ** 2 / np.sum(s_c ** 2)
        v1 = BASIS_SUP @ Vt_c[0]
        band_c, med_c = null_band(N, Yc.shape[1])
        # sigma-weighted difference-map coefficients: (I_obs - I_ref) / sigma(I), phased with the reference model
        Fref = (S["ref"].f[:, None] * np.exp(2j * np.pi * S["ref"].S @ S["x_ref"].reshape(4, 2).T)).sum(1)
        Z = ((res["Iobs"] - S["ref"].I(S["x_ref"])) / sig)[:, work]
        Zc = Z - Z.mean(0)
        _, s_d, Vt_d = np.linalg.svd(Zc, full_matrices=False)
        frac_d = s_d ** 2 / np.sum(s_d ** 2)
        band_d, med_d = null_band(N, Zc.shape[1])
        rng = np.random.default_rng(5)
        split_c = split_half_cos(Yc, rng)
        split_d = split_half_cos(Zc, rng)
        # maps: leading difference-map component, and the map a real shear of the refined rms would give
        phase = np.angle(Fref)[work]
        pc1_map, u = synth_maps(Vt_d[0][None, :] * s_d[0] / np.sqrt(N - 1), S, phase, FIG1["grid"])
        sd_shear = float(np.std(Yc @ (BASIS_SUP.T @ SHEAR)))
        shear_coef = (S["ref"].J(S["x_ref"]) @ SHEAR / sig)[work] * sd_shear
        shear_map, _ = synth_maps(shear_coef[None, :], S, phase, FIG1["grid"])
        r = float(np.corrcoef(pc1_map[0].ravel(), shear_map[0].ravel())[0, 1])
        np.savez(outdir / "fig1.npz", Xs=Xs, v1=v1, frac_c=frac_c, band_c=band_c, med_c=med_c, frac_d=frac_d, band_d=band_d,
                 med_d=med_d, pc1_map=pc1_map[0], shear_map=shear_map[0], u=u, sd_shear=sd_shear)
        summ = dict(n=N, refined_pc1=float(frac_c[0]), refined_pc1_band95=float(band_c[0]), refined_split=split_c,
                    refined_pc1_shear_cos=float(abs(v1 @ SHEAR)), refined_sd_shear=sd_shear,
                    maps_pc1=float(frac_d[0]), maps_pc1_band95=float(band_d[0]), maps_split=split_d,
                    maps_above_band=int(np.sum(frac_d > band_d)), maps_pc1_vs_shear_map_r=r,
                    shear_map_rms=float(shear_map.std()), pc1_map_rms=float(pc1_map.std()))
        (outdir / "fig1_summary.json").write_text(json.dumps(summ, indent=1))
        log(json.dumps(summ, indent=1))
        return summ
    finally:
        N = N_saved


if __name__ == "__main__":
    import sys
    run_fig1(OUT)                        # Figure 1 (seconds)
    run_fixed(OUT)                       # Figure 2 (about 2 min)
    run_fixed_null(OUT)
    run_fixed_soft(OUT)
    if "--sweeps" in sys.argv:           # noise-level and weight sweeps of Appendix C (about 20 min)
        for c in CONFIGS:
            run_all(c, OUT)
