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
    sh = pd.read_csv(RES / "fixed_soft.csv")
    for c in ("ref_detect", "dat_detect"):
        sh[c] = sh[c].astype(str).eq("True")
    print("planted shear (rms A): refined detections, intensity detections, median refined spread along shear:\n",
          sh.groupby("amp").agg(ref=("ref_detect", "sum"), dat=("dat_detect", "sum"), sd=("ref_sd_shear", "median")).round(4).to_string())
    if (RES / "fixed_null.csv").exists():
        nl = pd.read_csv(RES / "fixed_null.csv")
        print("null, 20 replicates: refined", nl.ref_detect.astype(str).eq("True").sum(), "intensities", nl.dat_detect.astype(str).eq("True").sum())
    return T, M, g


def draw(T, M, g, path):
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "legend.fontsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 400,
                         "savefig.bbox": "tight", "axes.titlelocation": "left"})
    C_REF, C_DAT = "#c2571a", "#1a1a1a"
    sh = pd.read_csv(RES / "fixed_soft.csv")
    for c in ("ref_detect", "dat_detect"):
        sh[c] = sh[c].astype(str).eq("True")
    det = sh.groupby("amp").agg(ref_det=("ref_detect", "mean"), dat_det=("dat_detect", "mean"))
    amps = det.index.values
    fig = plt.figure(figsize=(7.2, 5.6))
    gs = fig.add_gridspec(2, 3, hspace=0.75, wspace=0.7, left=0.1, right=0.97, top=0.91, bottom=0.1)
    axA, axB, axC = (fig.add_subplot(gs[0, i]) for i in range(3))
    axD, axE, axF = (fig.add_subplot(gs[1, i]) for i in range(3))
    modes = [("planted\ncost 5000", toy.D_RECT, "#1f5fa8", "#1f5fa8"), ("rotation\ncost 0", toy.ROT, "#8a8a8a", "#5f5f5f"),
             ("shear\ncost 50", toy.SHEAR, C_REF, "#b04e17")]
    for i, (name, v, c, tc) in enumerate(modes):
        off = np.array([0.0, -i * 2.6])
        P = toy.X0 + off
        V = v.reshape(4, 2) * 1.4
        for p, q in toy.BONDS:
            axA.plot(*zip(P[p], P[q]), color="black", lw=1.3, zorder=1)
        for p, q in toy.DIAGS:
            axA.plot(*zip(P[p], P[q]), color="black", lw=0.7, ls=(0, (2, 2)), zorder=1)
        axA.scatter(P[:, 0], P[:, 1], s=14, color="white", edgecolor="black", lw=0.9, zorder=3)
        for p in range(4):
            axA.annotate("", xy=P[p] + V[p], xytext=P[p], arrowprops=dict(arrowstyle="-|>", color=c, lw=1.2, mutation_scale=6), zorder=4)
        axA.text(1.5, off[1], name, ha="left", va="center", fontsize=7, color=tc)
    axA.set_xlim(-1.4, 4.4); axA.set_ylim(-2 * 2.6 - 1.4, 1.3); axA.set_aspect("equal"); axA.axis("off")
    axA.set_title("Restraint modes")
    order = ["refined, noise resampled", "posterior MCMC", "Hessian (Laplace)", "restraints only"]
    shear = T.loc[order, "var_mode0"].values
    y = np.arange(len(order))[::-1]
    axB.barh(y, shear, color=C_REF, height=0.6)
    axB.barh(y, 1 - shear, left=shear, color="#d9d9d9", height=0.6)
    for yi, sv in zip(y, shear):
        axB.text(sv - 0.03, yi, f"{sv:.2f}", ha="right", va="center", fontsize=7, color="white")
    axB.set_yticks(y); axB.set_yticklabels(["refined", "MCMC", "Hessian", "restraints"]); axB.set_xlim(0, 1); axB.set_xticks([0, 0.5, 1.0])
    axB.set_xlabel("Variance share in shear"); axB.set_title("No change: all\nshow the shear")
    Mk = M.loc[KEEP, KEEP].values
    axC.imshow(Mk, cmap="viridis", vmin=0, vmax=1)
    for i in range(len(KEEP)):
        for j in range(len(KEEP)):
            axC.text(j, i, f"{Mk[i, j]:.2f}", ha="center", va="center", fontsize=7, color="white" if Mk[i, j] < 0.75 else "black")
    axC.set_xticks(range(len(KEEP))); axC.set_xticklabels(SHORT, rotation=45, ha="right", rotation_mode="anchor")
    axC.set_yticks(range(len(KEEP))); axC.set_yticklabels(SHORT)
    for s_ in axC.spines.values():
        s_.set_visible(False)
    axC.tick_params(length=0); axC.set_title("Same covariance\nshape")
    axD.plot(amps, det.ref_det, color=C_REF, marker="s", ms=4, lw=1.2, label="refined models")
    axD.plot(amps, det.dat_det, color=C_DAT, marker="s", ms=4, mfc="white", lw=1.2, label="intensities")
    axD.axhline(0.05, color="#6B6B6B", lw=0.7, ls=(0, (1, 2)))
    axD.set_xticks(list(amps)); axD.set_xticklabels([f"{a:g}" for a in amps])
    axD.set_xlabel("Planted shear, rms (Å)"); axD.set_ylabel("Replicates with a\ndetected component")
    axD.set_ylim(-0.04, 1.08); axD.set_yticks([0, 0.5, 1.0]); axD.margins(x=0.08)
    axD.set_title("Along the shear: refined\ncalls a mode regardless"); axD.legend(loc="upper left", bbox_to_anchor=(0.0, 0.88))
    for k, (a, sub) in enumerate(sh.groupby("amp")):
        xj = k + np.random.default_rng(k).uniform(-0.15, 0.15, len(sub))
        axE.scatter(xj, sub.ref_sd_shear, s=8, color=C_REF, alpha=0.6, lw=0)
        axE.plot([k - 0.25, k + 0.25], [sub.ref_sd_shear.median()] * 2, color="black", lw=1.4)
    axE.set_xticks(range(len(amps))); axE.set_xticklabels([f"{a:g}" for a in amps])
    axE.set_xlabel("Planted shear, rms (Å)"); axE.set_ylabel("Refined spread along\nshear (Å)")
    axE.set_title("Spread with no change\nis already large"); axE.margins(y=0.15)
    axF.scatter(g.lam, g.ref, s=12, color=C_REF, marker="s", zorder=3, label="refined models")
    axF.scatter(g.lam, g.dat, s=12, edgecolor=C_DAT, marker="s", facecolor="white", zorder=3, label="intensities")
    axF.set_xscale("log"); axF.set_xticks([50, 500, 5000]); axF.set_xticklabels(["50", "500", "5000"])
    axF.set_xlabel("Restraint cost of planted\ndirection"); axF.set_ylabel("Planted change recovered")
    axF.set_ylim(-0.03, 1.1); axF.set_yticks([0, 0.5, 1.0]); axF.margins(x=0.08)
    axF.set_title("Against the restraints:\nlost to refinement"); axF.legend(loc="lower left")
    for ax, letter, dx in ((axA, "a", -0.3), (axB, "b", -0.62), (axC, "c", -0.62), (axD, "d", -0.55), (axE, "e", -0.62), (axF, "f", -0.5)):
        ax.text(dx, 1.03, letter, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")
    fig.savefig(path)
    plt.close(fig)


if __name__ == "__main__":
    T, M, g = summarise()
    draw(T, M, g, HERE.parent / "figures" / "toy_restraint_modes.png")
