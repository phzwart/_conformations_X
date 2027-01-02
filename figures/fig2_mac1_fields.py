"""The shared fields of the Mac1 series: leading displacement field, modifier field, per-residue amplitude.

Build code for figures/fig2_mac1_fields.pdf, as the figure in the paper was drawn.
Run with MAC1_DIR pointing at the analysis working copy; it defaults to code/mac1 beside this file.
"""
import os, pickle, numpy as np, matplotlib.pyplot as plt
from scipy.spatial import cKDTree
try:  # load Claude Science's figure helpers
    exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    print("figure helpers not loaded")
    apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}
MAC1_DIR = os.environ.get("MAC1_DIR",
    os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "code", "mac1"))
D = MAC1_DIR
g = pickle.load(open(f"{D}/.ovl/fig2.pkl", "rb"))
order, d_res, b_res, ca, u1, b1, key, X0 = g["order"], g["d_res"], g["b_res"], g["ca"], g["u1"], g["b1"], g["key"], g["X0"]
mates = pickle.load(open(f"{D}/.ovl/mates.pkl", "rb"))
dm, bm = d_res.mean(), b_res.mean()
ires = {}
for i, (c, r, an) in enumerate(key):
    if an == "CA": ires[(c, r)] = i
A = [o for o in order if o[0] == "A"]; B = [o for o in order if o[0] == "B"]
PA = np.array([ca[o] for o in A]); PB = np.array([ca[o] for o in B])
ALL = np.vstack([PA, PB]); C = ALL.mean(0)
V = np.linalg.svd(ALL - C, full_matrices=False)[2][:2]
if ((PA - C) @ V.T)[:, 0].mean() > ((PB - C) @ V.T)[:, 0].mean(): V = -V
xa, xb = (PA - C) @ V.T, (PB - C) @ V.T
UA = np.array([u1[ires[o]] for o in A]) @ V.T; UB = np.array([u1[ires[o]] for o in B]) @ V.T
BA = np.array([b1[ires[o]] for o in A]); BB = np.array([b1[ires[o]] for o in B])
vmax = max(np.abs(BA).max(), np.abs(BB).max())
Td = cKDTree(X0); touch = []
for P in mates:
    d, _ = Td.query(P); sel = d < 8.0
    if sel.sum(): touch.append((P[sel] - C) @ V.T)
apply_figure_style(sizes=(9, 8, 7))
fig = plt.figure(figsize=(7.05, 5.0), layout="constrained")
gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1])
ax, ax2, ax3 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])
SC = 300.0
lo = np.vstack([xa, xb]).min(0) - 9; hi = np.vstack([xa, xb]).max(0) + 9
BOX = dict(facecolor="white", edgecolor="none", pad=1.2)
for a in (ax, ax2):
    for t in touch: a.plot(t[:, 0], t[:, 1], ".", color="#DCDCDC", ms=1.6, zorder=0)
    for xy in (xa, xb): a.plot(xy[:, 0], xy[:, 1], "-", color="#A8A8A8", lw=1.0, zorder=2)
    a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([]); set_frame(a, "none")
    a.set_xlim(lo[0], hi[0]); a.set_ylim(lo[1], hi[1])
    a.text(xa[:, 0].mean(), lo[1]+1.5, "copy A", ha="center", va="bottom", fontsize=7, color="#3A3A3A", bbox=BOX, zorder=6)
    a.text(xb[:, 0].mean(), lo[1]+1.5, "copy B", ha="center", va="bottom", fontsize=7, color="#3A3A3A", bbox=BOX, zorder=6)
for xy, U in ((xa, UA), (xb, UB)):
    ax.quiver(xy[:, 0], xy[:, 1], U[:, 0]*SC, U[:, 1]*SC, color="#1F6FB4",
              angles="xy", scale_units="xy", scale=1, width=.005, zorder=4)
ax.set_title("displacement field 1")
for xy, Bv in ((xa, BA), (xb, BB)):
    s = ax2.scatter(xy[:, 0], xy[:, 1], c=Bv, cmap="RdBu_r", vmin=-vmax, vmax=vmax, s=10, zorder=4, edgecolors="none")
ax2.set_title("modifier field 1")
cb = fig.colorbar(s, ax=ax2, fraction=.046, pad=.02); cb.set_label("relative change in $B$", fontsize=7)
for a, lab in ((ax, "a"), (ax2, "b")): panel_letter(a, lab, dx=-0.05, dy=1.00)
x = np.arange(len(order)); nA = len(A); YMAX = 5.3
ax3.axhline(1, color="#D0D0D0", lw=.7, zorder=0)
iB = {o: i for i, o in enumerate(order)}
for c0, a0, b0 in (("B", 70, 72), ("B", 99, 106)):
    ix = [iB[(c0, i)] for i in range(a0, b0+1) if (c0, i) in iB]
    ax3.axvspan(min(ix)-.5, max(ix)+.5, color="#EDEDED", zorder=0)
    ax3.text(np.mean(ix), 4.35, "%s%d-%d" % (c0, a0, b0), ha="center", va="bottom", fontsize=7, color="#5A5A5A")
ln1, = ax3.plot(x, d_res/dm, "-", color="#1F6FB4", lw=1.1, label="displacement")
ln2, = ax3.plot(x, b_res/bm, "-", color="#C2622E", lw=1.1, label="modifier")
ax3.axvline(nA-.5, color="#9A9A9A", lw=.7, ls=(0, (3, 3)))
ax3.text(2, YMAX*.97, "copy A", ha="left", va="top", fontsize=7, color="#5A5A5A")
ax3.text(nA+3, YMAX*.97, "copy B", ha="left", va="top", fontsize=7, color="#5A5A5A")
ax3.set_xlim(-2, len(order)+1); ax3.set_ylim(0, YMAX)
ax3.set_xlabel("residue, in chain order"); ax3.set_ylabel("amplitude / protein mean")
ax3.set_xticks([])
fig.legend(handles=[ln1, ln2], loc="outside lower center", ncols=2, frameon=False, fontsize=8)
panel_letter(ax3, "c", dx=-0.055, dy=1.02)
# Shows: Mac1 shared fields on both copies against the crystal contacts. a: leading displacement field as arrows on the CA traces of copies A and B, with lattice atoms within 8 A in pale grey. b: the same traces coloured by the leading modifier field, relative B change -0.059 to 0.041, copy B stronger than copy A. c: per-residue amplitude over the protein mean. B70-B72 is 2.2x the mean in displacement and 1.5x in modifier; B99-B106 is 1.5x and 2.6x. Displacement correlates with lattice contact at r 0.42, still 0.38 after controlling for the reference B.
# Methods:
# 1. Fields from the three-level warp-plus-modifier fit of 34 ligand-free Mac1 crystals, truncated at 2.5 A, with displacement and modifier fields and their per-crystal numbers estimated together.
# 2. Panels a and b show the leading field of each kind, scaled by the standard deviation of its per-crystal number, so an arrow is the size of a typical crystal's departure from the reference.
# 3. Both copies in the asymmetric unit are drawn, with the atoms of symmetry copies that lie within 8 A, generated in P 4-3 from the deposited cell. CA atoms are projected onto the principal plane of the pair, the view rotated in that plane so copy A reads first; arrows are magnified 300-fold.
# 4. Panel c gives each residue the root mean square over its atoms and over the 34 crystals, divided by the protein mean, so the two fields can be read on one axis despite their different units.
# 5. Shaded bands mark the two regions discussed in the text; the dashed line divides the two copies. The view is cropped to the dimer, so contacting atoms outside it are not drawn.
# 6. The fields are fitted to intensities under no stereochemical restraints.
# Changed: the copy labels now carry a white background so they read over the contact cloud.
fig.savefig("fig2_mac1_fields.pdf")
check_figure(fig, "fig2_mac1_fields.pdf", final_width_in=7.2, min_pt=7)
fig.savefig(os.environ.get("CS_WORKDIR", ".") + "/.cache/fig2_check.png", dpi=200)
plt.close(fig)
