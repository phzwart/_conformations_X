"""The two-part series on the four-atom example: displacement and density components, fitted to intensities without restraints.

Whitened intensity residuals of every dataset against one common structure, fitted to their mean, are split into three orthogonal blocks:
scale and overall B; directions reachable by moving atoms of the reference (first order); everything else.
Under noise alone each block has identity covariance, so each has an exact Tracy-Widom reference.

    python series_layers.py     # writes series_layers.csv beside this file
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "toy"))
import restraint_toy as toy  # noqa: E402

N, REPS, SHEAR_SD, OCC_SD = 1000, 20, 0.055, 0.10


def blocks(S, sig):
    """orthonormal bases (rows) of the scale/B, displacement and remaining directions; and coordinates per displacement score"""
    w = S["work"]
    Iref = S["ref"].I(S["x_ref"])
    nuis = np.column_stack([Iref, Iref * S["ref"].s2])[w] / sig[w][:, None]
    basis = np.column_stack(toy.INTERNAL + [toy.ROT])
    D = (S["ref"].J(S["x_ref"]) @ basis)[w] / sig[w][:, None]
    Qn = np.linalg.qr(nuis)[0]
    Dp = D - Qn @ (Qn.T @ D)
    u, s, vt = np.linalg.svd(Dp, full_matrices=False)
    full = np.linalg.qr(np.column_stack([Qn, u, np.eye(len(Dp))]))[0][:, : len(Dp)]
    return Qn, u, full[:, Qn.shape[1] + u.shape[1]:], basis @ vt.T @ np.diag(1 / s), s


def common(S, sig, mean):
    """common structure: coordinates (centroid and orientation free only through the data), overall scale and B fitted to the mean intensities, no restraints"""
    w = S["work"]
    B = np.column_stack(toy.INTERNAL)
    base = S["ref"].B

    def model(p):
        fw = toy.Forward(toy.CONFIGS[S["name"]]["dmin"], base + p[1])
        return fw, S["x_ref"] + B @ p[2:]

    def res(p):
        fw, x = model(p)
        return ((np.exp(p[0]) * fw.I(x) - mean) / sig)[w] * np.sqrt(N)

    p = least_squares(res, np.zeros(7), x_scale=[.01, 1, .01, .01, .01, .01, .01]).x
    fw, x = model(p)
    out = dict(S)
    out["ref"], out["x_ref"] = fw, x
    return out


def intensities(S, a, occ):
    """a: shear amplitude (A rms per coordinate vector); occ: change of the occupancy of the first atom"""
    f = S["true"].f
    E = np.exp(2j * np.pi * np.einsum("hc,njc->nhj", S["true"].S, (toy.x0 + a[:, None] * toy.SHEAR).reshape(-1, 4, 2)))
    q = np.ones((len(a), 4))
    q[:, 0] += occ
    return np.abs(f * np.einsum("nhj,nj->nh", E, q)) ** 2


def leading(Y, null):
    Yc = Y - Y.mean(0)
    _, s, Vt = np.linalg.svd(Yc, full_matrices=False)
    l1 = s[0] ** 2 / (len(Y) - 1)
    return l1, float((1 + (null >= l1).sum()) / (1 + len(null))), Vt[0], float((s ** 2).sum() / (len(Y) - 1) - Y.shape[1])


def main(cfg="limited", shear=SHEAR_SD, occ=OCC_SD):
    S = toy.setup(cfg)
    sig = toy.eta_for(S, 3.0) * S["shape"]
    w = S["work"]
    Qn, Qd, Qr, to_x, sv = blocks(S, sig)
    rng = np.random.default_rng(1)
    nulls = {k: np.array([np.linalg.eigvalsh(np.cov(rng.normal(size=(N, p)), rowvar=False))[-1] for _ in range(5000)])
             for k, p in (("disp", Qd.shape[1]), ("dens", Qr.shape[1]))}
    print("reflections", int(w.sum()), "scale/B", Qn.shape[1], "displacement", Qd.shape[1], "remaining", Qr.shape[1], "singular values", sv.round(2))
    ds = Qd @ (Qd.T @ ((S["ref"].J(S["x_ref"]) @ toy.SHEAR)[w] / sig[w]))
    eps = 1e-3
    do = ((intensities(S, np.zeros(1), np.array([eps]))[0] - S["I0"]) / eps / sig)[w]
    print("share of an occupancy change of one atom in each block", [round(float((Q.T @ do) @ (Q.T @ do) / (do @ do)), 2) for Q in (Qn, Qd, Qr)])
    rows = []
    for case, (sa, so) in {"no change": (0, 0), "shear": (shear, 0), "occupancy": (0, occ), "both": (shear, occ)}.items():
        for r in range(REPS):
            g = np.random.default_rng([77, r, int(sa > 0), int(so > 0)])
            a, o = g.normal(0, 1, N) * sa, g.normal(0, 1, N) * so
            I = intensities(S, a, o) + g.normal(size=(N, len(sig))) * sig
            Sc = common(S, sig, I.mean(0))
            _, Qd, Qr, to_x, _ = blocks(Sc, sig)
            ds = Qd @ (Qd.T @ ((Sc["ref"].J(Sc["x_ref"]) @ toy.SHEAR)[w] / sig[w]))
            Y = ((I - Sc["ref"].I(Sc["x_ref"])) / sig)[:, w]
            l1, p1, v1, e1 = leading(Y @ Qd, nulls["disp"])
            l2, p2, v2, e2 = leading(Y @ Qr, nulls["dens"])
            x = to_x @ v1
            # cosine in the metric of the data: which observable displacement was found
            c = abs((Qd @ v1) @ ds) / np.linalg.norm(ds)
            score = (Y - Y.mean(0)) @ Qd @ v1
            rows.append(dict(data=cfg, case=case, rep=r, disp_l1=l1, disp_p=p1, dens_l1=l2, dens_p=p2, disp_excess=e1, dens_excess=e2, cos_shear_data=c,
                             cos_shear_coord=abs(x @ toy.SHEAR) / np.linalg.norm(x), **{f"x{i}": v for i, v in enumerate(x / np.linalg.norm(x) * np.sign(x @ toy.SHEAR))}, r_amplitude=abs(np.corrcoef(score, a)[0, 1]) if sa else np.nan))
    T = pd.DataFrame(rows)
    G = T.groupby("case", sort=False)
    print(pd.concat([G[["disp_p", "dens_p", "disp_excess", "dens_excess", "cos_shear_data", "cos_shear_coord", "r_amplitude"]].median().round(3),
                     G.apply(lambda d: pd.Series(dict(disp_called=int((d.disp_p < .05).sum()), dens_called=int((d.dens_p < .05).sum()))))], axis=1).to_string())
    return T


if __name__ == "__main__":
    runs = [("limited", SHEAR_SD, OCC_SD), ("resolved", SHEAR_SD, OCC_SD), ("resolved", 0.012, 0.03)]
    pd.concat([main(*r).assign(shear_sd=r[1], occ_sd=r[2]) for r in runs]).to_csv(HERE / "series_layers.csv", index=False)
