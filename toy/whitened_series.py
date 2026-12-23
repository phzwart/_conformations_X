"""Shared ensemble fit on the four-atom system, in restraint-whitened coordinates.

No crystal is refined. Each dataset contributes its intensity residual against one
ground-state model; to first order that residual is the structure-factor Jacobian
times a displacement. Displacements are draws from one shared Gaussian whose
covariance is low rank and diagonal in coordinates whitened by the restraint
Hessian, so that the restraint ensemble is the unit ball and a component is an
excess over it. The covariance is fitted by expectation-maximisation, marginal
over the per-crystal displacements, and the number of components is chosen by a
likelihood ratio calibrated with a parametric bootstrap from the fit without any.

    python toy/whitened_series.py        # tables in toy/results/whitened_*.csv
"""
from pathlib import Path
import numpy as np
import pandas as pd

import restraint_toy as T

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
N_CRYSTALS = 200
BOOT = 200
AMPS = (0.0, 0.055, 0.08, 0.11)
TARGET = 3.0
SEED = 20261223


def geometry():
    """whitening map, whitened design matrix, and the pieces each run needs"""
    S = T.setup("limited")
    sig = T.eta_for(S, TARGET) * S["shape"]
    work = S["work"]
    B = np.column_stack(T.INTERNAL)                       # 8 x 5, rigid-body modes removed
    Hi = B.T @ T.H_R @ B
    ev, V = np.linalg.eigh(Hi)
    L = V @ np.diag(np.sqrt(ev)) @ V.T                    # u = L delta: one unit of restraint energy per unit length
    Linv = np.linalg.inv(L)
    G = (S["ref"].J(S["x_ref"])[work] / sig[work][:, None]) @ B
    return dict(S=S, sig=sig, work=work, B=B, ev=ev, L=L, Linv=Linv, Gu=G @ Linv)


def simulate(gm, amp, n, rng):
    S, sig, work = gm["S"], gm["sig"], gm["work"]
    I_ref = S["ref"].I(S["x_ref"])
    Y = np.empty((n, work.sum()))
    for i in range(n):
        xt = T.x0 + (rng.normal(0, amp) * T.SHEAR if amp > 0 else 0.0)
        Y[i] = ((S["true"].I(xt) + rng.normal(size=len(sig)) * sig - I_ref) / sig)[work]
    return Y


def loglik(Y, Gu, mean, Lam):
    r = Y - Gu @ mean
    if Lam is None or Lam.shape[1] == 0:
        return -0.5 * np.sum(r ** 2)
    W = Gu @ Lam
    K = W.shape[1]
    Minv = np.linalg.inv(np.eye(K) + W.T @ W)             # Woodbury
    quad = np.sum(r ** 2) - np.einsum('ij,jk,ik->', r @ W, Minv, r @ W)
    _, ld = np.linalg.slogdet(np.eye(K) + W.T @ W)
    return -0.5 * (quad + len(Y) * ld)


def em(Y, Gu, K, iters=400, seed=0):
    """maximum likelihood of mean and low-rank covariance, marginal over per-crystal draws"""
    rng = np.random.default_rng(seed)
    P = np.linalg.solve(Gu.T @ Gu, Gu.T)                  # pseudo-inverse of the design
    if K == 0:
        mean = P @ Y.mean(0)
        return mean, np.zeros((Gu.shape[1], 0)), loglik(Y, Gu, mean, None)
    Lam = rng.normal(0, 0.05, (Gu.shape[1], K))
    mean = P @ Y.mean(0)
    for _ in range(iters):
        W = Gu @ Lam
        Sz = np.linalg.inv(np.eye(K) + W.T @ W)           # posterior covariance of the latent draw
        r = Y - Gu @ mean
        Ez = r @ W @ Sz                                   # n x K posterior means
        Ezz = len(Y) * Sz + Ez.T @ Ez
        Lam = np.linalg.solve(Gu.T @ Gu, Gu.T @ (r.T @ Ez)) @ np.linalg.inv(Ezz)
        mean = P @ (Y.mean(0) - Gu @ (Lam @ Ez.mean(0)))
    return mean, Lam, loglik(Y, Gu, mean, Lam)


def describe(gm, Lam):
    """each component as an rms displacement in Angstrom and its share along the shear"""
    out = []
    for k in range(Lam.shape[1]):
        v = Lam[:, k]
        d = gm["Linv"] @ v                                # back to internal coordinates
        nrm = np.linalg.norm(d)
        out.append(dict(rms_A=float(nrm), shear_share=float((d[0] / nrm) ** 2) if nrm > 0 else np.nan))
    return out


def run():
    gm = geometry()
    Gu = gm["Gu"]
    rows, boot_rows = [], []
    print("restraint eigenvalues :", np.round(gm["ev"], 1))
    print("whitened design values:", np.round(np.linalg.svd(Gu, compute_uv=False), 3))

    # null distribution of the likelihood ratio, simulated from the no-component fit
    rng = np.random.default_rng(SEED)
    for b in range(BOOT):
        Yb = simulate(gm, 0.0, N_CRYSTALS, np.random.default_rng(SEED + 10_000 + b))
        _, _, l0 = em(Yb, Gu, 0)
        _, _, l1 = em(Yb, Gu, 1, seed=b)
        boot_rows.append(dict(rep=b, lr=2 * (l1 - l0)))
    boot = pd.DataFrame(boot_rows)
    thr = float(np.percentile(boot.lr, 95))
    print(f"bootstrap null: median {boot.lr.median():.2f}  95th {thr:.2f}  max {boot.lr.max():.2f}")

    for amp in AMPS:
        Y = simulate(gm, amp, N_CRYSTALS, np.random.default_rng(SEED + int(amp * 1000)))
        _, _, l0 = em(Y, Gu, 0)
        _, Lam, l1 = em(Y, Gu, 1, seed=1)
        c = describe(gm, Lam)[0]
        lr = 2 * (l1 - l0)
        rows.append(dict(amp_A=amp, lr=lr, detected=lr > thr, threshold=thr, **c))
        print(f"amp {amp:5.3f}  LR {lr:8.2f}  {'detected' if lr > thr else 'not detected':12s}"
              f"  rms {c['rms_A']:.4f} A  shear share {c['shear_share']:.3f}")

    # the spread of independently refined models, in the same whitened coordinates
    A = gm["S"]["ref"].J(T.x0)[gm["work"]] / gm["sig"][gm["work"]][:, None]
    A = A.T @ A
    M = np.linalg.pinv(A + T.H_R)
    Cw = gm["L"] @ (gm["B"].T @ (M @ A @ M) @ gm["B"]) @ gm["L"]
    ew = np.linalg.eigvalsh(Cw)[::-1]
    print("refined-model spread, whitened eigenvalues:", np.round(ew / ew.max(), 3))

    OUT.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(OUT / "whitened_series.csv", index=False)
    boot.to_csv(OUT / "whitened_bootstrap.csv", index=False)
    pd.DataFrame(dict(mode=range(5), restraint_eigenvalue=gm["ev"],
                      whitened_design=np.linalg.svd(Gu, compute_uv=False),
                      refined_spread=ew / ew.max())).to_csv(OUT / "whitened_modes.csv", index=False)
    return pd.DataFrame(rows), boot


if __name__ == "__main__":
    run()
