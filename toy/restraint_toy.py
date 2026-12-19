"""Four-atom restraint toy (Figure 1 and Appendix C).

Four point atoms on a 1.5 A square with bond (sigma 0.02 A) and diagonal (sigma 0.20 A)
restraints. For each noise level, 200 datasets with a planted rectangular deformation are
refined independently against their intensities plus the restraints; the leading principal
component of the refined models is compared with the planted, rotation and shear modes, and
with the leading component of the sigma-whitened intensities.

    python toy/restraint_toy.py        # writes figures/toy_restraint_modes.png and toy/toy4_reps.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

# ---------------------------------------------------------------- geometry and restraints
a = 1.5
X0 = np.array([[-a / 2, -a / 2], [a / 2, -a / 2], [a / 2, a / 2], [-a / 2, a / 2]])
x0 = X0.ravel()
bonds = [(0, 1), (1, 2), (2, 3), (3, 0)]
diags = [(0, 2), (1, 3)]
pairs = bonds + diags
sigs = np.array([0.02] * 4 + [0.20] * 2)
ideal = np.array([np.linalg.norm(X0[i] - X0[j]) for i, j in pairs])


def restr_res(x):
    X = x.reshape(4, 2)
    return np.array([(np.linalg.norm(X[i] - X[j]) - d0) / s for (i, j), d0, s in zip(pairs, ideal, sigs)])


def restr_jac(x):
    X = x.reshape(4, 2)
    J = np.zeros((6, 8))
    for r, ((i, j), s) in enumerate(zip(pairs, sigs)):
        u = X[i] - X[j]
        u = u / np.linalg.norm(u) / s
        J[r, 2 * i:2 * i + 2] = u
        J[r, 2 * j:2 * j + 2] = -u
    return J


# ---------------------------------------------------------------- 2D molecular transform
L, dmin, B = 6.0, 1.0, 10.0
hk = [(h, k) for h in range(-6, 7) for k in range(-6, 7)
      if (h > 0 or (h == 0 and k > 0)) and np.hypot(h, k) / L <= 1 / dmin]
S = np.array(hk, float) / L
f = 6.0 * np.exp(-B * (S ** 2).sum(1) / 4)
m = len(S)


def Icalc(x):
    F = (f[:, None] * np.exp(2j * np.pi * S @ x.reshape(4, 2).T)).sum(1)
    return np.abs(F) ** 2


def Ijac(x):
    E = f[:, None] * np.exp(2j * np.pi * S @ x.reshape(4, 2).T)
    F = E.sum(1)
    J = np.zeros((m, 8))
    for j in range(4):
        dF = 2j * np.pi * E[:, j][:, None] * S
        J[:, 2 * j:2 * j + 2] = 2 * np.real(np.conj(F)[:, None] * dF)
    return J


def unit(v):
    v = v - np.tile(v.reshape(4, 2).mean(0), 4)
    return v / np.linalg.norm(v)


sgn = np.sign(X0)
d_rect = unit(np.column_stack([sgn[:, 0], -sgn[:, 1]]).ravel())
rot = unit(np.column_stack([-X0[:, 1], X0[:, 0]]).ravel())
ev, V = np.linalg.eigh(restr_jac(x0).T @ restr_jac(x0))
soft = unit(V[:, np.where(ev > 1e-8 * ev.max())[0][0]])


def leading(Y):
    _, s, Vt = np.linalg.svd(Y - Y.mean(0), full_matrices=False)
    return Vt[0]


def kabsch_fit(Y, ref):
    out = np.empty_like(Y)
    R0c = ref.reshape(4, 2) - ref.reshape(4, 2).mean(0)
    for n, y in enumerate(Y):
        Pc = y.reshape(4, 2) - y.reshape(4, 2).mean(0)
        U, _, Vt = np.linalg.svd(Pc.T @ R0c)
        D = np.diag([1, np.sign(np.linalg.det(U @ Vt))])
        out[n] = (Pc @ (U @ D @ Vt)).ravel()
    return out


# ---------------------------------------------------------------- simulation
def simulate(amp=0.06, N=200, reps=5, etas=np.logspace(-2.5, 0.5, 10)):
    I0 = Icalc(x0)
    JI0 = Ijac(x0)
    rows = []
    for e_i, eta in enumerate(etas):
        sI = eta * I0.mean()
        for r in range(reps):
            rng = np.random.default_rng(1000 * e_i + r)
            an = rng.normal(0, amp, N)
            Xt = x0[None, :] + an[:, None] * d_rect[None, :]
            Iobs = np.array([Icalc(x) for x in Xt]) + rng.normal(0, sI, (N, m))
            Xr = np.empty((N, 8))
            for n in range(N):
                fun = lambda x: np.concatenate([(Iobs[n] - Icalc(x)) / sI, restr_res(x)])
                jac = lambda x: np.vstack([-Ijac(x) / sI, restr_jac(x)])
                Xr[n] = least_squares(fun, x0, jac=jac, method="lm").x
            Xc = Xr - np.tile(Xr.reshape(N, 4, 2).mean(1), (1, 4)).reshape(N, 8)
            v_raw = leading(Xc)
            v_sup = leading(kabsch_fit(Xr, x0))
            vI = leading((Iobs - I0) / sI)
            vdat = unit(np.linalg.lstsq(JI0 / sI, vI, rcond=1e-6)[0])
            rows.append(dict(eta=eta, rep=r, I_over_sig=I0.mean() / sI,
                             raw_planted=abs(unit(v_raw) @ d_rect), raw_rot=abs(unit(v_raw) @ rot),
                             raw_soft=abs(unit(v_raw) @ soft), sup_planted=abs(unit(v_sup) @ d_rect),
                             sup_soft=abs(unit(v_sup) @ soft), dat_planted=abs(vdat @ d_rect),
                             dat_soft=abs(vdat @ soft), dat_rot=abs(vdat @ rot),
                             shrink=np.polyfit(an, Xc @ d_rect, 1)[0]))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- figure
def draw(df, path):
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "legend.fontsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 400,
                         "savefig.bbox": "tight"})
    g = df.groupby("I_over_sig")
    mu, sd = g.mean(numeric_only=True), g.std(numeric_only=True)
    xs = mu.index.values
    fig = plt.figure(figsize=(7.2, 3.1))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.8, 1.45, 1.0], wspace=0.5, left=0.04, right=0.99, top=0.82, bottom=0.33)
    axA, axB, axC = (fig.add_subplot(gs[i]) for i in range(3))
    modes = [("planted\n(bond-resisted)", d_rect, "#1f5fa8", "#1f5fa8"),
             ("rotation\n(null space)", rot, "#8a8a8a", "#5f5f5f"),
             ("shear\n(softest)", soft, "#c2571a", "#b04e17")]
    for i, (name, v, c, tc) in enumerate(modes):
        off = np.array([0.0, -i * 2.55])
        P = X0 + off
        Vv = v.reshape(4, 2) * 1.5
        for p, q in bonds:
            axA.plot(*zip(P[p], P[q]), color="black", lw=1.4, zorder=1)
        for p, q in diags:
            axA.plot(*zip(P[p], P[q]), color="black", lw=0.7, ls=(0, (2, 2)), zorder=1)
        axA.scatter(P[:, 0], P[:, 1], s=20, color="white", edgecolor="black", lw=0.9, zorder=3)
        for p in range(4):
            axA.annotate("", xy=P[p] + Vv[p], xytext=P[p],
                         arrowprops=dict(arrowstyle="-|>", color=c, lw=1.3, mutation_scale=7), zorder=4)
        axA.text(1.45, off[1], name, ha="left", va="center", fontsize=7, color=tc)
    axA.set_xlim(-1.5, 4.3); axA.set_ylim(-2 * 2.55 - 1.4, 1.4); axA.set_aspect("equal"); axA.axis("off")
    axA.set_title("Displacement\nmodes", loc="left")
    series = [("raw_planted", "refined → planted", "#1f5fa8", "o", "-"),
              ("raw_rot", "refined → rotation", "#6B6B6B", "s", "--"),
              ("sup_soft", "refined, superposed → shear", "#c2571a", "^", "-."),
              ("dat_planted", "intensities → planted", "black", "D", "-")]
    for col, lab, c, mk, ls in series:
        axB.errorbar(xs, mu[col], yerr=sd[col], color=c, marker=mk, ms=3.5, lw=1.2, ls=ls, capsize=1.5, label=lab)
    for ax in (axB, axC):
        ax.set_xscale("log"); ax.invert_xaxis()
        ax.set_xticks([300, 30, 3, 0.3]); ax.set_xticklabels(["300", "30", "3", "0.3"])
        ax.set_xlabel("Mean I/σ(I)"); ax.set_ylim(-0.05, 1.15); ax.set_yticks([0, 0.5, 1.0]); ax.margins(x=0.04)
    axB.set_ylabel("|cos| to leading component")
    axB.set_title("Weak data turn refined spread\ntowards restraint modes", loc="left")
    h, l = axB.get_legend_handles_labels()
    fig.legend(h, l, loc="upper left", bbox_to_anchor=(0.27, 0.13), ncol=2, handlelength=2.4, columnspacing=1.2)
    axC.errorbar(xs, mu["shrink"], yerr=sd["shrink"], color="#1f5fa8", marker="o", ms=3.5, lw=1.2, capsize=1.5)
    axC.set_ylabel("Refined / true amplitude")
    axC.set_title("Restraints shrink the\nplanted change", loc="left")
    for ax, letter, dx, dy in ((axA, "a", -0.12, 1.0), (axB, "b", -0.2, 1.13), (axC, "c", -0.27, 1.13)):
        ax.text(dx, dy, letter, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")
    fig.savefig(path)
    plt.close(fig)


if __name__ == "__main__":
    df = simulate()
    df.to_csv(HERE / "toy4_reps.csv", index=False)
    print(df.groupby("I_over_sig").mean(numeric_only=True).drop(columns="rep").round(3).to_string())
    draw(df, ROOT / "figures" / "toy_restraint_modes.png")
