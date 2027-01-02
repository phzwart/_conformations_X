"""The shared deformation against independently refined models, with the permutation null.

Build code for figures/fig3_refined_overlap.pdf, as the figure in the paper was drawn.
Run with MAC1_DIR pointing at the analysis working copy; it defaults to code/mac1 beside this file.
"""
import os, pickle, numpy as np, matplotlib.pyplot as plt
try:  # load Claude Science's figure helpers
    exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    print("figure helpers not loaded")
    apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}
MAC1_DIR = os.environ.get("MAC1_DIR",
    os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "code", "mac1"))
D = MAC1_DIR
g = pickle.load(open(f"{D}/.ovl/cos_bf.pkl", "rb"))
d_w, offd, nw, lev, zmain = g["d"], g["offd"], g["nw"], g["lev"], g["z"]
N = len(d_w)
print("matched mean %.4f median %.4f ; permuted median %.4f ; z %.1f" % (d_w.mean(), np.median(d_w), np.median(offd), zmain))
apply_figure_style(sizes=(9,8,7))
fig,(ax,ax2)=plt.subplots(1,2,figsize=(7.05,3.0),layout="constrained",gridspec_kw=dict(width_ratios=[1,1.3]))
v=ax.violinplot([offd],positions=[0],widths=.62,showextrema=False)
for b in v['bodies']: b.set_facecolor("#C4C4C4"); b.set_edgecolor("#8A8A8A"); b.set_alpha(1.); b.set_linewidth(.6)
ax.plot([-.31,.31],[np.median(offd)]*2,"-",color="#4A4A4A",lw=1.6,zorder=3)
rr=np.linspace(-.20,.20,N); np.random.default_rng(3).shuffle(rr)
ax.plot(1+rr,d_w,"o",ms=3.0,mfc="#1F6FB4",mec="none",zorder=2)
ax.plot([.69,1.31],[np.median(d_w)]*2,"-",color="#0F4C81",lw=1.8,zorder=3)
ax.axhline(0,color="#D0D0D0",lw=.7,zorder=0)
ax.set_xticks([0,1]); ax.set_xticklabels(["crystal labels\npermuted","matched\ncrystal"])
ax.set_ylabel("cosine with the refined displacement")
ax.set_xlim(-.62,1.62); ax.set_ylim(-.62,.72)
ax.text(.5,.955,"mean %.2f, %.1f null SD above zero"%(d_w.mean(),zmain),transform=ax.transAxes,ha="center",va="top",fontsize=8,color="#0F4C81")
panel_letter(ax,"a",dx=-0.27)
lvs=["rigid","stretch","level0","level1","level2"]; nm=["rigid","strain","20 A","14 A","10 A"]
m=np.array([lev[l][0] for l in lvs]); sd=np.array([lev[l][2] for l in lvs]); col=["#9A9A9A","#9A9A9A"]+["#1F6FB4"]*3
ax2.axhline(0,color="#D0D0D0",lw=.7,zorder=0)
for i in range(5):
    ax2.errorbar(i,m[i],yerr=2*sd[i],fmt="o" if i>1 else "s",ms=4.5,color=col[i],ecolor=col[i],elinewidth=1.1,capsize=2.5,zorder=3)
ax2.set_xticks(range(5)); ax2.set_xticklabels(nm)
ax2.set_xlabel("displacement field, by length scale"); ax2.set_ylabel("cosine with the refined displacement")
ax2.set_xlim(-.62,4.62); ax2.set_ylim(-.11,.40)
ax2.text(.985,.955,"every scale agrees",transform=ax2.transAxes,ha="right",va="top",fontsize=8,color="#0F4C81")
ax2.text(.985,.030,"rigid and strain: no agreement",transform=ax2.transAxes,ha="right",va="bottom",fontsize=8,color="#5A5A5A")
panel_letter(ax2,"b",dx=-0.20)
# Shows: a: matched against permuted cosine, violin of 1122 permuted pairs beside 34 matched crystals, cosine up. Matched mean 0.28, median 0.30; permuted-pair median -0.02; 8.4 null SD above zero. b: per component, point with twice its null SD, component across, cosine up. Rigid -0.00 and strain +0.03 agree with nothing; 20 A +0.23, 14 A +0.13, 10 A +0.10.
# Methods:
# 1. Per-crystal coefficients from the three-level fit of 34 ligand-free crystals that carries both displacement and B-modifier fields, truncated at 2.5 A, mapped to per-atom displacement by its own 450 displacement columns.
# 2. Observed displacement from each crystal's own independently refined model, brought into the reference frame by the per-chain CA superposition, over all 2542 non-hydrogen protein atoms.
# 3. Both fields centred across the 34 crystals, then compared as a cosine; the displacement columns alone in panel a, each column group on its own in panel b.
# 4. Null in panel a is the cosine of every mismatched crystal pair; the quoted null SD is from 20000 derangements of the crystal labels, which tests the mean.
# 5. Null in panel b is 4000 label permutations per component; bars are twice its standard deviation.
# 6. The fields are fitted to intensities under no stereochemical restraints, so they share no prior with the refined models.
# Changed: recomputed from the warp-plus-modifier fit in place of the four-level displacement-only fit; the 7 A group is gone, since this fit has three levels; mean cosine 0.28 and z 8.4 in place of 0.28 and 8.9.
fig.savefig("fig3_refined_overlap.pdf")
check_figure(fig,"fig3_refined_overlap.pdf",final_width_in=7.2,min_pt=7)
fig.savefig(os.environ.get("CS_WORKDIR",".")+"/.cache/fig3_check.png", dpi=200)
plt.close(fig)
