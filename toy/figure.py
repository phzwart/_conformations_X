"""Figure 1 and the numbers of Section 5.1 from the tables in toy/results/.

    python toy/restraint_toy.py     # writes toy/results/ (about 20 min on two cores)
    python toy/figure.py            # prints the numbers and writes figures/toy_restraint_modes.png
"""
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import restraint_toy as toy  # noqa: E402

RES = HERE / "results"


def load(cfg):
    dw = pd.read_csv(RES / f"weights_{cfg}.csv", keep_default_na=False, na_values=[""])
    for c in ("ref_detect", "dat_detect", "ref_detect_raw"):
        dw[c] = dw[c].astype(str).eq("True")
    ws = {float(k): v for k, v in json.loads((RES / f"wstar_{cfg}.json").read_text()).items()}
    dw["is_cv"] = [ws[t] == w for t, w in zip(dw.target, dw.w)]
    return dw, ws


def summarise():
    F = {}
    for cfg in ("resolved", "limited"):
        dw, ws = load(cfg)
        cv = dw[dw.is_cv]
        nul, pl = cv[cv.kind == "null"], cv[cv.kind == "planted"]
        F[cfg] = dict(null=nul.groupby("target")[["ref_detect", "dat_detect"]].mean(),
                      null_counts=(int(nul.ref_detect.sum()), int(nul.dat_detect.sum()), len(nul)),
                      rec=pl.groupby("target")[["ref_data_cos", "dat_data_cos"]].agg(["mean", "std"]),
                      best=dw[dw.kind == "planted"].groupby(["target", "w"]).ref_data_cos.mean().groupby("target").max(),
                      null_cost=nul.groupby("target").ref_cost.mean(), ws=ws)
        print(cfg, "free-likelihood weights:", ws)
        print(cfg, "null detections, refined %d / intensities %d of %d" % F[cfg]["null_counts"])
        print(pd.concat([F[cfg]["rec"].xs("mean", axis=1, level=1), F[cfg]["best"].rename("ref_best"),
                         F[cfg]["null_cost"].rename("null_ref_cost")], axis=1).round(3).to_string())
    dd = pd.read_csv(RES / "directions_limited.csv")
    dirs = dd.groupby(["target", "dir"]).agg(lam=("lam", "first"), ref=("ref_data_cos", "mean"),
                                             dat=("dat_data_cos", "mean"), w=("w", "first")).reset_index()
    d3 = dirs[dirs.target == 3]
    print("2.0 A, I/sigma 3 directions: intensities %.2f-%.2f, refined %.2f-%.2f, Spearman %.2f"
          % (d3.dat.min(), d3.dat.max(), d3.ref.min(), d3.ref.max(), d3[["lam", "ref"]].corr("spearman").iloc[0, 1]))
    return F, d3


def draw(F, d3, path):
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "legend.fontsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 400,
                         "savefig.bbox": "tight", "axes.titlelocation": "left"})
    C_REF, C_DAT = "#c2571a", "#1a1a1a"
    STY = {"resolved": dict(ls="-", marker="o"), "limited": dict(ls="--", marker="s")}
    fig = plt.figure(figsize=(7.2, 5.4))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.2], hspace=0.62, wspace=0.42, left=0.08, right=0.97, top=0.91, bottom=0.16)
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

    def xaxis(ax):
        ax.set_xscale("log"); ax.invert_xaxis(); ax.set_xticks([100, 10, 1]); ax.set_xticklabels(["100", "10", "1"])
        ax.set_xlabel("Mean I/σ(I)")

    for cfg in ("resolved", "limited"):
        rec = F[cfg]["rec"]; xs = rec.index.values
        axB.errorbar(xs, rec[("ref_data_cos", "mean")], yerr=rec[("ref_data_cos", "std")], color=C_REF, ms=3.5, lw=1.2, capsize=1.5, **STY[cfg])
        axB.errorbar(xs, rec[("dat_data_cos", "mean")], yerr=rec[("dat_data_cos", "std")], color=C_DAT, ms=3.5, lw=1.2, capsize=1.5, **STY[cfg])
        axB.plot(xs, F[cfg]["best"].values, color=C_REF, lw=0.8, ls=":", marker=STY[cfg]["marker"], ms=2.5, mfc="white")
        nl = F[cfg]["null"]; xs = nl.index.values
        axC.plot(xs, nl["ref_detect"], color=C_REF, ms=3.5, lw=1.2, **STY[cfg])
        axC.plot(xs, nl["dat_detect"], color=C_DAT, ms=3.5, lw=1.2, **STY[cfg])
    xaxis(axB); axB.set_ylim(0, 1.15); axB.set_yticks([0, 0.5, 1.0]); axB.set_ylabel("Planted change recovered")
    axB.set_title("Intensities keep the planted change\nto weaker data")
    axC.axhline(0.05, color="#6B6B6B", lw=0.7, ls=(0, (1, 2)))
    axC.text(0.62, 0.09, "nominal 5%", fontsize=7, color="#6B6B6B", ha="right")
    xaxis(axC); axC.set_ylim(-0.04, 1.1); axC.set_yticks([0, 0.5, 1.0]); axC.set_ylabel("Null replicates with\na detected component")
    axC.set_title("Without a planted change, refined\nmodels still report a mode")
    axD.scatter(d3.lam, d3.ref, s=14, color=C_REF, marker="s", zorder=3)
    axD.scatter(d3.lam, d3.dat, s=14, edgecolor=C_DAT, marker="s", facecolor="white", zorder=3)
    axD.set_xscale("log"); axD.set_xticks([50, 500, 5000]); axD.set_xticklabels(["50", "500", "5000"])
    axD.set_xlabel("Restraint cost of planted direction"); axD.set_ylabel("Planted change recovered")
    axD.set_ylim(0, 1.15); axD.set_yticks([0, 0.5, 1.0]); axD.margins(x=0.06)
    axD.set_title("2.0 Å, I/σ(I) 3: stiff directions lost\nto refinement, kept by intensities")
    axD.legend(handles=[Line2D([], [], ls="", marker="s", color=C_REF, ms=4, label="refined models"),
                        Line2D([], [], ls="", marker="s", mfc="white", mec=C_DAT, ms=4, label="intensities")], loc="lower left")
    handles = [Line2D([], [], color=C_REF, lw=1.2, marker="o", ms=3.5, label="refined models, free-likelihood weight"),
               Line2D([], [], color=C_DAT, lw=1.2, marker="o", ms=3.5, label="whitened intensities"),
               Line2D([], [], color="#555555", lw=1.2, ls="-", marker="o", ms=3.5, label="1.0 Å (resolved)"),
               Line2D([], [], color=C_REF, lw=0.8, ls=":", marker="o", ms=2.5, mfc="white", label="refined models, best of six weights"),
               Line2D([], [], color="white", lw=0, label=" "),
               Line2D([], [], color="#555555", lw=1.2, ls="--", marker="s", ms=3.5, label="2.0 Å (unresolved)")]
    fig.legend(handles=handles, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.0), columnspacing=2.0, handlelength=2.6)
    for ax, letter, dx, dy in ((axA, "a", -0.08, 1.02), (axB, "b", -0.2, 1.13), (axC, "c", -0.26, 1.13), (axD, "d", -0.2, 1.13)):
        ax.text(dx, dy, letter, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")
    fig.savefig(path)
    plt.close(fig)


if __name__ == "__main__":
    F, d3 = summarise()
    draw(F, d3, HERE.parent / "figures" / "toy_restraint_modes.png")
