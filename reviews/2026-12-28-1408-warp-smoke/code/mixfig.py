
import os,sys; sys.path.insert(0,".")
exec(open(os.environ["CS_PLUGINS"]+"/claude-science/skills/sci-core-figure-style/kernel.py","rb").read())
import mix; from mix import *
import matplotlib.pyplot as plt
F=pickle.load(open(DX/"fit62.pkl","rb"))["F"]; cc=np.array([np.load(OUT/"stage1"/(d+".npz"))["cell"][2] for d in IDS_MIX])
BLK={"warp":np.asarray(F.al),"B field":np.asarray(F.be),"density":np.asarray(F.A)}
def T2(Y,k):
    A=Y[k]; B=Y[~k]; d=A.mean(0)-B.mean(0); S=((len(A)-1)*np.cov(A.T,ddof=1)+(len(B)-1)*np.cov(B.T,ddof=1))/(len(A)+len(B)-2)
    return float(len(A)*len(B)/(len(A)+len(B))*d@np.linalg.solve(np.atleast_2d(S)+1e-12*np.eye(len(np.atleast_2d(S))),d))
def resid(Y,x): X=np.c_[np.ones(len(x)),x]; return Y-X@np.linalg.lstsq(X,Y,rcond=None)[0]
rg=np.random.default_rng(11); sub=np.where((GRP=="ligand")|(GRP=="soaked"))[0]; isl=GRP[sub]=="ligand"; st={}
for nm,Y in BLK.items():
    Y=Y[sub]; Yr=resid(Y,cc[sub])
    st[nm]=(T2(Y,isl),np.array([T2(Y,rg.permutation(isl)) for _ in range(5000)]),T2(Yr,isl),np.array([T2(Yr,rg.permutation(isl)) for _ in range(5000)]))
for nm in st: print(nm,"raw T2 %.2f p %.3f | cell removed %.2f p %.3f"%(st[nm][0],(st[nm][1]>=st[nm][0]).mean(),st[nm][2],(st[nm][3]>=st[nm][2]).mean()))
apply_figure_style(sizes=(10,9,8)); fig,ax=plt.subplots(1,3,figsize=(10.8,3.7),layout="constrained")
C={"native":"#6B6B6B","ligand":"#B2182B","soaked":"#2166AC"}; MK={"native":"o","ligand":"D","soaked":"s"}
a=ax[0]
for g in ("native","soaked","ligand"):
    k=GRP==g; a.scatter(cc[k],F.al[k,0],s=38 if g=="ligand" else 26,marker=MK[g],color=C[g],label=g,zorder=3 if g=="ligand" else 2)
a.set_xlabel("Cell axis c (Å)"); a.set_ylabel("First warp number"); a.legend(loc="upper right"); panel_letter(a,"a")
a=ax[1]; w=.36
for i,nm in enumerate(("warp","B field","density")):
    t,n0,t2,n2=st[nm]
    a.bar(i-w/2,t,w,color="#B2182B",label="as measured" if i==0 else None); a.bar(i+w/2,t2,w,color="#9a9a9a",label="cell axis c removed" if i==0 else None)
    a.plot([i-w,i],[np.quantile(n0,.95)]*2,color="black",lw=1.2); a.plot([i,i+w],[np.quantile(n2,.95)]*2,color="black",lw=1.2)
a.set_xticks(range(3),["warp","B field","density"]); a.set_ylabel("Ligand against soaked\n(Hotelling $T^2$)"); a.set_ylim(0,19); a.legend(loc="upper right"); panel_letter(a,"b")
a.text(.03,.985,"black line: 95% of\nthe permutations",transform=a.transAxes,va="top",ha="left",fontsize=8,color="#6B6B6B")
a=ax[2]; one=-51.2116; two=dict(real=-50.8385,null=[-51.1323,-52.0508,-51.9459,-50.7573,-52.3422,-50.1151]); thr=dict(real=-49.4557,null=[-49.6684,-47.8027,-49.8464,-48.1253,-48.7749,-49.7924,-48.3976,-48.6223]); cell=-52.1499
a.axhline(one,color="black",lw=1,ls="--"); a.text(2.45,one,"one cluster",ha="right",va="bottom",fontsize=8)
for i,(nm,q) in enumerate((("ligand\nagainst rest",two),("native, ligand,\nsoaked",thr))):
    a.scatter([i]*len(q["null"]),q["null"],s=16,color="#9a9a9a",label="random splits, same sizes" if i==0 else None)
    a.scatter(i,q["real"],s=70,marker="D",color="#B2182B",label="the real grouping" if i==0 else None,zorder=3)
a.scatter(2,cell,s=70,marker="D",color="#B2182B"); a.set_xticks(range(3),["ligand\nagainst rest","native, ligand,\nsoaked","short cell\nagainst long"])
a.set_ylabel("Held out over crystals\n(log likelihood per reflection)"); a.set_ylim(-53.2,-46.6); a.legend(loc="lower right"); panel_letter(a,"c")
# Shows: Mixing native, ligand and soaked crystals. The first warp number follows cell axis c, the ligand-against-soaked difference dies when c is removed, and the real groupings do no better than random splits of the same sizes.
# Changed: the note in panel b moved off the bars and reworded, panel c legend moved off the points and back to the annotation size, both panels given limits.
# Methods:
# 1. One displacement model, rigid through three B fields, fitted over all 62 crystals at once; density components fitted after it, with the geometry held fixed.
# 2. Panel b: Hotelling T-squared between the 8 crystals with a modelled ligand and the 20 soaked crystals PanDDA called empty, both from the later collection batches; the line is the 95th percentile of 5000 permutations of the label.
# 3. Cell removed means each number was regressed on cell axis c first.
# 4. Panel c: components fitted on five sixths of the crystals, a held-out crystal assigned from half its own reflections and scored on the other half, summed over all 62.
# 5. Random splits keep the group sizes and shuffle the membership.
fig.savefig("mac1_mixed_series.png",dpi=170); check_figure(fig,"mac1_mixed_series.png",final_width_in=10.8,min_pt=8); plt.close(fig)
