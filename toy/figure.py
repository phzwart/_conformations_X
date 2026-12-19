"""Figure 1 and the numbers of Section 5.1 from the tables in toy/results/.

    python toy/restraint_toy.py [--sweeps]   # writes toy/results/
    python toy/figure.py                     # prints the numbers and writes figures/toy_restraint_modes.png
"""
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import restraint_toy as toy  # noqa: E402

RES = HERE / "results"
ORDER = ["refined, noise resampled", "refined, planted change", "posterior MCMC", "Hessian (Laplace)", "restraints only"]
LABELS = ["refined, no change", "refined, planted change", "MCMC samples", "posterior Hessian", "restraints only"]
KEEP = ["refined, noise resampled", "posterior MCMC", "Hessian (Laplace)", "Hessian sandwich", "restraints only"]
SHORT = ["refined", "MCMC", "Hessian", "sandwich", "restraints"]


def summarise():
    T = pd.read_csv(RES / "fixed_modes.csv", index_col=0)
    M = pd.read_csv(RES / "fixed_overlap.csv", index_col=0)
    curv = pd.read_csv(RES / "fixed_curvature.csv")
    dd = pd.read_csv(RES / "fixed_directions.csv")
    g = dd.groupby("dir").agg(lam=("lam", "first"), ref=("ref_data_cos_sup", "mean"), dat=("dat_data_cos", "mean"))
    print("share of internal variance along the shear:\n", T["var_mode0"].round(3).to_string())
    print("leading mode |cos| with planted, refined planted:", round(T.loc["refined, planted change", "cos_planted"], 3))
    print("covariance overlap:\n", M.round(2).to_string())
    print("curvature along restraint eigenmodes:\n", curv.round(1).to_string(index=False))
    stiff = g[g.lam > 4000].loc[[f"eig{k}" for k in range(1, 5)]]
    print("directions: refined shear %.3f, bond modes max %.3f; intensities %.2f-%.2f; Spearman %.2f"
          % (g.loc["eig0", "ref"], stiff.ref.max(), g.dat.min(), g.dat.max(), g[["lam", "ref"]].corr("spearman").iloc[0, 1]))
    if (RES / "weights_limited.csv").exists():
        for cfg in ("resolved", "limited"):
            dw = pd.read_csv(RES / f"weights_{cfg}.csv", keep_default_na=False, na_values=[""])
            ws = {float(k): v for k, v in json.loads((RES / f"wstar_{cfg}.json").read_text()).items()}
            cv = dw[[ws[t] == w for t, w in zip(dw.target, dw.w)]]
            nul = cv[cv.kind == "null"]
            print(f"sweep {cfg}: null detections at free-likelihood weight, refined {nul.ref_detect.astype(str).eq('True').sum()}"
                  f" / intensities {nul.dat_detect.astype(str).eq('True').sum()} of {len(nul)}")
        pt = pd.read_csv(RES / "weights_limited.csv", keep_default_na=False, na_values=[""])
        pt = pt[(pt.target == 3) & (pt.w == 1.0)]
        for k, sub in pt.groupby("kind"):
            print(f"2.0 A, I/sigma 3, w = 1, {k}: refined detected {sub.ref_detect.astype(str).eq('True').sum()}/5, "
                  f"intensities {sub.dat_detect.astype(str).eq('True').sum()}/5; intensity recovery {sub.dat_data_cos.mean():.3f}")
    return T, M, g


def draw(T, M, g, path):
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "legend.fontsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 400,
                         "savefig.bbox": "tight", "axes.titlelocation": "left"})
    C_REF, C_DAT = "#c2571a", "#1a1a1a"
    fig = plt.figure(figsize=(7.2, 5.8))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.1], hspace=0.65, wspace=0.5, left=0.1, right=0.97, top=0.92, bottom=0.1)
    axA, axB = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    axC, axD = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
    modes = [("planted\ncost 5000", toy.D_RECT, "#1f5fa8", "#1f5fa8"), ("rotation\ncost 0", toy.ROT, "#8a8a8a", "#5f5f5f"),
             ("shear\ncost 50", toy.SHEAR, C_REF, "#b04e17")]
    for i, (name, v, c, tc) in enumerate(modes):
        off = np.array([i * 2.9, 0.0])
        P = toy.X0 + off
        V = v.reshape(4, 2) * 1.5
        for p, q in toy.BONDS:
            axA.plot(*zip(P[p], P[q]), color="black", lw=1.4, zorder=1)
        for p, q in toy.DIAGS:
            axA.plot(*zip(P[p], P[q]), color="black", lw=0.7, ls=(0, (2, 2)), zorder=1)
        axA.scatter(P[:, 0], P[:, 1], s=18, color="white", edgecolor="black", lw=0.9, zorder=3)
        for p in range(4):
            axA.annotate("", xy=P[p] + V[p], xytext=P[p], arrowprops=dict(arrowstyle="-|>", color=c, lw=1.3, mutation_scale=7), zorder=4)
        axA.text(off[0], -1.45, name, ha="center", va="top", fontsize=7, color=tc)
    axA.set_xlim(-1.3, 2 * 2.9 + 1.3); axA.set_ylim(-2.75, 1.4); axA.set_aspect("equal"); axA.axis("off")
    axA.set_title("Modes of four restrained atoms")

    shear = T.loc[ORDER, "var_mode0"].values
    stiff = T.loc[ORDER, [f"var_mode{j}" for j in range(1, 5)]].sum(axis=1).values
    y = np.arange(len(ORDER))[::-1]
    axB.barh(y, shear, color=C_REF, height=0.6, label="shear (cost 50)")
    axB.barh(y, stiff, left=shear, color="#d9d9d9", height=0.6, label="bond modes (cost ≥ 5000)")
    for yi, sv in zip(y, shear):
        axB.text(sv - 0.02, yi, f"{sv:.2f}", ha="right", va="center", fontsize=7, color="white")
    axB.set_yticks(y); axB.set_yticklabels(LABELS); axB.set_xlim(0, 1.0); axB.set_xticks([0, 0.5, 1.0])
    axB.set_xlabel("Share of internal variance"); axB.set_title("Every ensemble puts its\nspread in the shear")
    axB.legend(loc="upper center", bbox_to_anchor=(0.4, -0.28), ncol=2, handlelength=1.2, columnspacing=1.0)

    Mk = M.loc[KEEP, KEEP].values
    axC.imshow(Mk, cmap="viridis", vmin=0, vmax=1)
    for i in range(len(KEEP)):
        for j in range(len(KEEP)):
            axC.text(j, i, f"{Mk[i, j]:.2f}", ha="center", va="center", fontsize=7, color="white" if Mk[i, j] < 0.75 else "black")
    axC.set_xticks(range(len(KEEP))); axC.set_xticklabels(SHORT, rotation=40, ha="right", rotation_mode="anchor")
    axC.set_yticks(range(len(KEEP))); axC.set_yticklabels(SHORT)
    for s_ in axC.spines.values():
        s_.set_visible(False)
    axC.tick_params(length=0); axC.set_title("Covariance overlap\nbetween ensembles")

    axD.scatter(g.lam, g.ref, s=14, color=C_REF, marker="s", zorder=3, label="refined models")
    axD.scatter(g.lam, g.dat, s=14, edgecolor=C_DAT, marker="s", facecolor="white", zorder=3, label="intensities")
    axD.set_xscale("log"); axD.set_xticks([50, 500, 5000]); axD.set_xticklabels(["50", "500", "5000"])
    axD.set_xlabel("Restraint cost of planted direction"); axD.set_ylabel("Planted change recovered")
    axD.set_ylim(-0.03, 1.1); axD.set_yticks([0, 0.5, 1.0]); axD.margins(x=0.06)
    axD.set_title("Refinement recovers only\nthe shear"); axD.legend(loc="center left")
    for ax, letter, dx in ((axA, "a", -0.1), (axB, "b", -0.52), (axC, "c", -0.45), (axD, "d", -0.22)):
        ax.text(dx, 1.02, letter, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")
    fig.savefig(path)
    plt.close(fig)


if __name__ == "__main__":
    T, M, g = summarise()
    draw(T, M, g, HERE.parent / "figures" / "toy_restraint_modes.png")
