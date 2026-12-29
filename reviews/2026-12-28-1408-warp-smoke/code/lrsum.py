import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from lr import *
from scipy.stats import spearmanr
E={}
for k in range(6):
    f=DD/("k4_d0_%d.pkl"%k)
    if f.exists(): E.update(pickle.load(open(f,"rb"))["E"])
n=sorted(E); g=lambda a:np.array([E[i][a] for i in n]); print("crystals",len(n))
for a,b in (("rigid","scale and B"),("stretch","rigid"),("warp 1","stretch"),("warp 2","warp 1"),("warp 3","warp 2"),("warp 4","warp 3"),("warp 2","stretch"),("warp 4","stretch"),("random 2","stretch"),("random 4","stretch"),("warp 4","scale and B"),("density, warp 4","warp 4"),("density, warp 4","density, no warp"),("density, warp 4","density, warp 2"),("density alone","scale and B"),("density, warp 4","density alone"),("density, warp 4","scale and B")): x=g(a)-g(b); print("  %-18s over %-18s mean %8.4f median %8.4f improved %2d/%d"%(a,b,x.mean(),np.median(x),(x>0).sum(),len(n)))
# against the earlier full-rank warp, same crystals, same common cell
Z={}
for k in range(6): Z.update(pickle.load(open(OUT/"iw"/("z0_%d.pkl"%k),"rb"))["E"])
for a,b in (("warp 4","warp, shared"),("density, warp 4","density")): x=g(a)-np.array([Z[i][b] for i in n]); print("  low rank '%s' against free warp per crystal: mean %.4f better %d/%d"%(a,x.mean(),(x>0).sum(),len(n)))
q=lambda X:np.linalg.qr(X)[0]; B=[fields(d) for d in (0,1)]; F={k:pickle.load(open(DD/("k4_d%d_%s.pkl"%k),"rb"))["F"] for k in [(0,"all"),(1,"all")]+[(0,j) for j in range(6) if (DD/("k4_d0_%d.pkl"%j)).exists()]}
P={k:B[k[0]][0][:,f.wi].astype(float)@f.V for k,f in F.items()}; print("field size rms A over atoms",[round(float(x),4) for x in np.sqrt((P[0,"all"]**2).sum(0)/NA)])
ov=lambda a,b:(np.linalg.svd(q(a).T@q(b),compute_uv=False)**2).mean(); f0=F[0,"all"]; W=B[0][0][:,f0.wi].astype(float); sd=np.sqrt(f0.s2)[f0.lev]; rg=np.random.default_rng(1)
Rn={K:[ov(W@(rg.normal(size=(len(sd),K))*sd[:,None]),P[0,"all"][:,:K]) for _ in range(200)] for K in (1,2,4)}
for K in (1,2,4): print("first %d fields: overlap draw 0 with draw 1 %.4f | folds"%(K,ov(P[0,"all"][:,:K],P[1,"all"][:,:K])),[round(ov(P[0,"all"][:,:K],P[k][:,:K]),2) for k in P if k[1]!="all"],"| random smooth fields mean %.3f, 97.5%% %.3f"%(np.mean(Rn[K]),np.percentile(Rn[K],97.5)))
u=lambda X:np.linalg.svd(X-X.mean(0),full_matrices=False)[0]; print("density numbers against warp numbers over crystals, principal cosines",np.linalg.svd(u(f0.A)[:,:3].T@u(f0.al)[:,:4],compute_uv=False).round(2))
cells=np.array([np.load(OUT/"stage1"/(d+".npz"))["cell"] for d in IDS]); print("numbers per crystal against cell a, c",[(round(float(np.corrcoef(f0.al[:,j],cells[:,0])[0,1]),2),round(float(np.corrcoef(f0.al[:,j],cells[:,2])[0,1]),2)) for j in range(4)]); print("largest numbers",[[(IDS[i][-3:],round(float(f0.al[i,j]),1)) for i in np.argsort(-abs(f0.al[:,j]))[:3]] for j in range(4)])
# where
ri=np.array([RI[(a[0],a[1])] for a in AT]); cnt=np.bincount(ri,minlength=NR); pr_=lambda Phi:np.sqrt(np.bincount(ri,(Phi.reshape(NA,3,-1)**2).sum((1,2)),minlength=NR)/cnt); nm=lambda i:"%s%d"%RES[i]; nn=np.array([r[1] for r in RES]); LP={"Lys102":range(99,106),"Ile131":range(128,135),"Phe156":range(154,161)}
for K,js in (("1",[0]),("2",[1]),("3",[2]),("4",[3]),("all four",[0,1,2,3])):
    R=pr_(P[0,"all"][:,js]); tot=np.sqrt((R**2*cnt).sum()); Nl=np.array([(lambda v:v*tot/np.sqrt((v**2*cnt).sum()))(pr_(W@(rg.normal(size=(len(sd),len(js)))*sd[:,None]))) for _ in range(1000)]); z=(R-Nl.mean(0))/Nl.std(0); mx=((Nl-Nl.mean(0))/Nl.std(0)).max(1); lim=np.percentile(mx,95)
    print("field",K,"search limit z %.1f, above:"%lim,[(nm(i),round(float(z[i]),1)) for i in np.argsort(-z) if z[i]>lim][:12],"largest",[nm(i) for i in np.argsort(-R)[:10]],"share in B %.2f"%((R[CH=="B"]**2*cnt[CH=="B"]).sum()/tot**2),"loops",{c+l:(lambda k:round(float((np.sqrt((Nl[:,k]**2).mean(1))>=np.sqrt((R[k]**2).mean())).mean()),3))((CH==c)&np.isin(nn,list(v))) for c in "AB" for l,v in LP.items()})
bf=np.array([np.mean([a[5] for a in AT if (a[0],a[1])==r]) for r in RES]); R=pr_(P[0,"all"]); print("size against B factor rank r %.2f, random %.2f"%(spearmanr(R,bf)[0],np.mean([spearmanr(v,bf)[0] for v in Nl])))
