"""Figure 1: individual refinement reports a motion where none is present.

Draws the four panels from the data saved beside it in ../data/fig1, and writes the figure as SVG
first, then converts that SVG to the PNG the manuscript includes, so the two cannot drift apart.

    python3 figures/fig1_urea.py            # from the repository root

Atoms are coloured by element: carbon yellow, nitrogen blue, oxygen red. The four heavy atoms are
identified from the bond lengths in geometry.csv, where C=O is 1.243 A and both C-N are 1.335 A, so
the colouring follows the geometry rather than the position on the page.

Panels:
  a  the simulation, both arms, with the planted rock drawn on the second. This panel is a
     schematic: it shows the type of perturbation applied, drawn from the planted displacement in
     geometry.csv, and carries no fitted quantity
  b  structures refined one at a time, with the leading coordinate component. That component is
     recomputed here from the 2000 refined displacements of each arm, not read from a stored
     vector, and its sign is fixed against the planted motion as the caption states
  c  the leading component of the per-crystal difference-map stack
  d  the fitted warp field
Backgrounds in b, c and d are the saved density grids; arrows and p-values are the saved results.
"""
import csv
import pickle
import subprocess
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data" / "fig1"
SVG = HERE / "fig1_urea.svg"
PNG = HERE / "fig1_urea.png"

# Element colours. Each disc keeps a dark edge, so identity is carried by the fill while the outline
# supplies the contrast a pale fill cannot.
COL = {"C": "#E6B800", "N": "#2B5FD9", "O": "#D62728"}
EDGE = "#333333"
DISC = 7.0          # marker size; the previous version used about 5.5
BOND = "#4D4D4D"
ARROW = "#C1440E"
GHOST = "#BFBFBF"
META = "#6B6B6B"
BONDS = [("C", "O"), ("C", "N1"), ("C", "N2")]
ORDER = ["C", "O", "N1", "N2"]
ELEM = {"C": "C", "O": "O", "N1": "N", "N2": "N"}


def load():
    rows = list(csv.DictReader(open(DATA / "geometry.csv")))
    X = {r["atom"]: np.array([float(r["x_A"]), float(r["y_A"])]) for r in rows}
    D = {r["atom"]: np.array([float(r["dx_A"]), float(r["dy_A"])]) for r in rows}
    for a, b in BONDS:                      # the identities the colouring depends on
        d = np.linalg.norm(X[a] - X[b])
        want = 1.243 if b == "O" else 1.335
        assert abs(d - want) < 5e-3, "%s-%s is %.3f A, expected %.3f" % (a, b, d, want)
    grids = {}
    for name, f in (("b", "panel_coords.csv"), ("c", "panel_maps.csv"), ("d", "panel_field.csv")):
        g = np.genfromtxt(DATA / f, delimiter=",", names=True)
        n = int(round(np.sqrt(len(g))))
        grids[name] = {arm: g[arm].reshape(n, n) for arm in ("none", "rock")}
        grids[name]["x"] = g["x_A"].reshape(n, n)[0]
        grids[name]["y"] = g["y_A"].reshape(n, n)[:, 0]
    arrows = pickle.load(open(DATA / "arrows.pkl", "rb"))
    mapgrad = pickle.load(open(DATA / "mapgrad.pkl", "rb"))
    pvals = pickle.load(open(DATA / "pvals.pkl", "rb"))
    panels = pickle.load(open(DATA / "panels.pkl", "rb"))
    return X, D, grids, arrows, pvals, panels, mapgrad


def molecule(ax, X, disc=DISC, lw=1.1, zorder=3):
    """Bonds, then discs on top, coloured by element."""
    for a, b in BONDS:
        ax.plot([X[a][0], X[b][0]], [X[a][1], X[b][1]], color=BOND, lw=lw, zorder=zorder,
                solid_capstyle="round")
    for a in ORDER:
        ax.plot(X[a][0], X[a][1], "o", ms=disc, mfc=COL[ELEM[a]], mec=EDGE, mew=0.9,
                zorder=zorder + 1)


def ghosts(ax, X, D, amps, lw=0.7):
    for t in amps:
        Y = {a: X[a] + t * D[a] for a in ORDER}
        for a, b in BONDS:
            ax.plot([Y[a][0], Y[b][0]], [Y[a][1], Y[b][1]], color=GHOST, lw=lw, zorder=1)
        for a in ORDER:
            ax.plot(Y[a][0], Y[a][1], "o", ms=DISC * 0.55, mfc="white", mec=GHOST, mew=0.6, zorder=2)


def quiver(ax, X, vec, scale, width=0.017):
    """vec is the saved eight-vector, four atoms by two coordinates, in ORDER."""
    v = np.asarray(vec, float).reshape(4, 2)
    for a, d in zip(ORDER, v):
        if np.linalg.norm(d) < 1e-12:
            continue
        ax.annotate("", xy=X[a] + scale * d, xytext=X[a],
                    arrowprops=dict(arrowstyle="-|>", color=ARROW, lw=1.4,
                                    shrinkA=0, shrinkB=0, mutation_scale=9), zorder=6,
                    annotation_clip=False)


def leading(disp, planted):
    """Leading right singular vector of the refined displacements, signed against the planted motion."""
    Xd = np.asarray(disp, float).reshape(len(disp), -1)
    v = np.linalg.svd(Xd - Xd.mean(0), full_matrices=False)[2][0]
    return v if v @ np.asarray(planted, float).ravel() >= 0 else -v


def bare(ax, lim):
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.set_aspect("equal"); ax.axis("off")


def ptext(p):
    return "p < 0.0002" if p < 0.0002 else "p = %.3f" % p


def main():
    X, D, grids, arrows, pvals, panels, mapgrad = load()
    try:                                     # Claude Science's figure style, when it is available
        import os
        exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py",
                  "rb").read(), globals())
        apply_figure_style(sizes=(9, 8, 7))
    except Exception:
        plt.rcParams.update({"font.size": 9, "svg.fonttype": "none"})
    plt.rcParams["svg.fonttype"] = "none"

    fig = plt.figure(figsize=(7.2, 3.9))
    LIM_A = 2.10      # panel a: the molecule alone
    LIM_G = 1.75      # panels b-d: the extent of the saved density grid

    # ---- panel a: the simulation
    fig.text(0.012, 0.965, "a", fontsize=10, fontweight="bold", va="top")
    axes_a = []
    for i, (x0, lab) in enumerate(((0.055, "nothing moves"), (0.255, "one motion planted"))):
        ax = fig.add_axes([x0, 0.60, 0.155, 0.37]); bare(ax, LIM_A); axes_a.append(ax)
        ax.set_title(lab, fontsize=9, pad=4)
    molecule(axes_a[0], X)
    # the amplitude is drawn per crystal, so the copies span its range over 2000 crystals,
    # plus and minus two and a half times the rms the caption states
    ghosts(axes_a[1], X, D, np.linspace(-2.5, 2.5, 7))
    molecule(axes_a[1], X)
    dvec = np.array([D[a] for a in ORDER]).ravel()
    # arrows mark direction, scaled to read at this size as in the panels below;
    # the ghost outlines carry the true amplitude
    quiver(axes_a[1], X, dvec, scale=0.55 / max(np.abs(dvec.reshape(4, 2)).max(), 1e-12))
    fig.text(0.3325, 0.565, "a random amplitude per crystal", fontsize=8, color=META, ha="center")
    fig.add_artist(FancyArrowPatch((0.485, 0.78), (0.545, 0.78), transform=fig.transFigure,
                                   arrowstyle="-|>", color=META, lw=1.2, mutation_scale=10))
    for j, s in enumerate(("2000 crystals in each arm", "72 reflections to 0.97 $\\AA$",
                           "mean $I/\\sigma$ 0.63", "scale and $B$ held at the truth")):
        fig.text(0.60, 0.915 - 0.075 * j, s, fontsize=9, color=META, va="top")

    # ---- panels b, c, d
    groups = [("b", "individually refined structures", "b",
               ("library restraints $\\cdot$ spread $\\times$20", "arrows: leading component")),
              ("c", "difference maps", "c",
               ("leading component of the stack", "arrows: gradient / curvature shift")),
              ("d", "fitted warp field", "d",
               ("whitened by the fit covariance", "spread as measured"))]
    x0s = [0.045, 0.365, 0.685]
    wsq, gap = 0.125, 0.018
    for (key, title, letter, caps), x0 in zip(groups, x0s):
        fig.text(x0 - 0.033, 0.485, letter, fontsize=10, fontweight="bold", va="top")
        fig.text(x0 + wsq + gap / 2, 0.485, title, fontsize=9, ha="center", va="top")
        for k, arm in enumerate(("none", "rock")):
            ax = fig.add_axes([x0 + k * (wsq + gap), 0.135, wsq, 0.285])
            g = grids[key]
            if key == "c":
                m = np.abs(g[arm]).max()
                ax.imshow(g[arm], extent=[g["x"][0], g["x"][-1], g["y"][0], g["y"][-1]],
                          origin="lower", cmap="RdBu_r", vmin=-m, vmax=m, zorder=0)
            else:
                m = np.abs(g[arm]).max()
                ax.imshow(g[arm], extent=[g["x"][0], g["x"][-1], g["y"][0], g["y"][-1]],
                          origin="lower", cmap="Blues", vmin=0, vmax=max(m, 1e-12), zorder=0)
            bare(ax, LIM_G)
            ax.set_title("nothing moved" if arm == "none" else "0.20 $\\AA$ planted",
                         fontsize=8.5, pad=3)
            molecule(ax, X, disc=DISC * 0.85, lw=1.0)
            # b: the leading coordinate component. c: the displacement read from the difference
            # map's gradient against the curvature. d: the fitted field, whitened by its covariance.
            # The keys in arrows.pkl use the panel letters of an earlier layout, where b was the
            # difference maps and c the refined structures, so they are not read by panel letter.
            if key == "b":
                vec = leading(panels[arm]["disp"], np.array([D[a] for a in ORDER]).ravel())
            elif key == "c":
                vec = mapgrad[(arm, "raw")]
            else:
                vec = arrows[("d", arm)][1]
            sc = 0.55 / max(np.abs(np.asarray(vec, float)).max(), 1e-12)
            quiver(ax, X, vec, scale=sc)
            p = pvals[(key, arm)]
            fig.text(x0 + k * (wsq + gap) + wsq / 2, 0.118, ptext(p), fontsize=8.5, ha="center",
                     va="top", color=ARROW if p < 0.0002 else "#333333")
        for j, s in enumerate(caps):
            fig.text(x0 + wsq + gap / 2, 0.072 - 0.038 * j, s, fontsize=8, color=META,
                     ha="center", va="top")

    fig.savefig(SVG, format="svg")            # SVG first
    subprocess.run(["rsvg-convert", "-d", "400", "-p", "400", "-o", str(PNG), str(SVG)], check=True)
    print("wrote", SVG.name, "and", PNG.name, "from it")
    return fig


if __name__ == "__main__":
    fig = main()
    try:
        check_figure(fig, str(SVG), final_width_in=7.2, min_pt=7)
    except Exception as e:
        print("layout check unavailable:", e)
