import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from mw import *
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
E={}; folds=[k for k in range(6) if (DD/("k%d%d_d0_%d.pkl"%(KW,KB,k))).exists()]
for k in folds: E.update(pickle.load(open(DD/("k%d%d_d0_%d.pkl"%(KW,KB,k)),"rb"))["E"])
n=sorted(E); g=lambda a:np.array([E[i][a] for i in n]); print("crystals",len(n))
prs=[("rigid","scale and B"),("stretch","rigid")]+[("warp 1","stretch"),("warp 2","warp 1"),("warp 3","warp 2"),("molecule B","warp 3"),("B field 1","molecule B"),("B field 2","B field 1"),("B field 3","B field 2"),("B field 3","molecule B"),("B field random","molecule B"),("B field, no warp","stretch"),("B field 3","B field, no warp"),("B field 3","scale and B"),("density 1","no density, last fit"),("density 2","density 1"),("density 3","density 2"),("density random","no density, last fit"),("density 3","no density, last fit"),("density 3","B field 3"),("density 3","density, no B field"),("density 3","scale and B")]
for a,b in prs: x=g(a)-g(b); print("  %-22s over %-22s mean %8.4f median %8.4f improved %2d/%d  smallest %.4f largest %.4f"%(a,b,x.mean(),np.median(x),(x>0).sum(),len(n),x.min(),x.max()))
O={}
for k in folds: O.update(pickle.load(open(DB/("k33_d0_%d.pkl"%k),"rb"))["E"])
h=lambda a:np.array([O[i][a] for i in n])
for a in ("scale and B","rigid","stretch","warp 3","B field 3","no density, last fit","density 1","density 2","density 3"): x=g(a)-h(a); print("  moving against fixed solvent, %-22s mean %.4f median %.4f better %d/%d"%(a,x.mean(),np.median(x),(x>0).sum(),len(n)))
for a,b_ in (("rigid","scale and B"),("stretch","rigid"),("warp 3","stretch"),("B field 3","warp 3"),("density 3","no density, last fit"),("density 3","scale and B")): print("  layer %-10s fixed %.4f moving %.4f"%(a,(h(a)-h(b_)).mean(),(g(a)-g(b_)).mean()))
Fo=pickle.load(open(DB/"k33_d0_all.pkl","rb"))["F"]
q=lambda X:np.linalg.qr(X)[0]; Fs={k:pickle.load(open(DD/("k%d%d_d%d_%s.pkl"%(KW,KB,*k)),"rb"))["F"] for k in [(0,"all")]+[(0,j) for j in folds]}; Bw=[fields(d)[0] for d in (0,)]; Bb=[bfields(d)[0].astype(float) for d in (0,)]; f0=Fs[0,"all"]; t=[l[0] for l in fields(0)[1]]; nw=len(t); PW={k:Bw[k[0]][:,f.wi].astype(float)@f.V[0] for k,f in Fs.items()}; PB={k:Bb[k[0]][:,f.bi-nw]@f.V[1] for k,f in Fs.items()}; ov=lambda a,b:(np.linalg.svd(q(a).T@q(b),compute_uv=False)**2).mean(); rg=np.random.default_rng(1)
lb=np.array([int(l[0][-1]) for l in bfields(0)[1][1:]]); sdb=np.sqrt(f0.s2[1])[lb]; Wb=Bb[0][:,1:]
print("B fields, rms over atoms (relative change of B)",np.sqrt((PB[0,"all"]**2).mean(0)).round(4),"warp rms A",np.sqrt((PW[0,"all"]**2).sum(0)/NA).round(4),"molecule contrast %.4f"%np.sqrt(f0.vs[-1]))
be=f0.be@PB[0,"all"].T; print("size of the fitted change of B: rms %.3f, 99.9%% %.3f, largest %.3f"%(np.sqrt((be**2).mean()),np.percentile(abs(be),99.9),abs(be).max()))
for K in (1,2,3): R_=[ov(Wb@(rg.normal(size=(len(sdb),K))*sdb[:,None]),PB[0,"all"][:,:K]) for _ in range(300)]; print("B fields, first %d: draws %.4f folds"%(K,1.),[round(float(ov(PB[0,"all"][:,:K],PB[k][:,:K])),2) for k in PB if k[1]!="all"],"random %.3f (97.5%% %.3f)"%(np.mean(R_),np.percentile(R_,97.5)),"| warp fields, folds",[round(float(ov(PW[0,"all"][:,:K],PW[k][:,:K])),2) for k in PW if k[1]!="all"])
u=lambda X:np.linalg.svd(X-X.mean(0),full_matrices=False)[0]; pc=lambda a,b:np.linalg.svd(u(a).T@u(b),compute_uv=False).round(2).tolist(); rnd=np.percentile([np.linalg.svd(u(rg.normal(size=(34,3))).T@u(rg.normal(size=(34,3))),compute_uv=False) for _ in range(500)],97.5,0).round(2).tolist()
print("over crystals, principal cosines: B numbers with warp numbers",pc(f0.be,f0.al),"density with warp",pc(f0.A,f0.al),"density with B",pc(f0.A,f0.be),"density with both",pc(f0.A,np.c_[f0.al,f0.be]),"random 97.5%",rnd)
cells=np.array([np.load(OUT/"stage1"/(d+".npz"))["cell"] for d in IDS]); isg=np.array([np.median(np.load(OUT/"stage1"/(d+".npz"))["I"]/np.load(OUT/"stage1"/(d+".npz"))["sI"]) for d in IDS]); R0n=["overall B","B proportional","axial","solvent amount","solvent B"]
for nme,X in (("warp",f0.al),("B field",f0.be)): print(nme,"numbers against",{l:[round(float(np.corrcoef(X[:,j],v)[0,1]),2) for j in range(3)] for l,v in [("a",cells[:,0]),("c",cells[:,2]),("I/s",isg)]+[(m,f0.c0[:,i]) for i,m in enumerate(R0n)]},"largest",[[(IDS[i][-3:],round(float(X[i,j]),1)) for i in np.argsort(-abs(X[:,j]))[:3]] for j in range(3)])
print("which cross pairs, r of B numbers (rows) with warp numbers",np.corrcoef(f0.be.T,f0.al.T)[:3,3:].round(2).tolist())
ri=np.array([RI[(a[0],a[1])] for a in AT]); cnt=np.bincount(ri,minlength=NR); pr_=lambda P:np.sqrt(np.bincount(ri,(P**2).sum(1),minlength=NR)/cnt); nm=lambda i:"%s%d"%RES[i]; nn=np.array([r[1] for r in RES]); LP={"Lys102":range(99,106),"Ile131":range(128,135),"Phe156":range(154,161)}; bf_=np.array([np.mean([a[5] for a in AT if (a[0],a[1])==r]) for r in RES])
for K,js in (("1",[0]),("2",[1]),("3",[2]),("all three",[0,1,2])):
    P=PB[0,"all"][:,js]; R=pr_(P); tot=np.sqrt((R**2*cnt).sum()); Nl=np.array([(lambda v:v*tot/np.sqrt((v**2*cnt).sum()))(pr_(Wb@(rg.normal(size=(len(sdb),len(js)))*sdb[:,None]))) for _ in range(1000)]); z=(R-Nl.mean(0))/Nl.std(0); mx=((Nl-Nl.mean(0))/Nl.std(0)).max(1); lim=np.percentile(mx,95); o=np.argsort(-R)[:12]
    print("B field",K,"limit z %.1f largest z %.1f (p %.3f) above"%(lim,z.max(),(mx>=z.max()).mean()),[(nm(i),round(float(z[i]),1)) for i in np.argsort(-z) if z[i]>lim][:12],"largest",[(nm(i),round(float(P[ri==i,0].mean()),3)) if len(js)==1 else nm(i) for i in o],"in B %.2f"%((R[CH=="B"]**2*cnt[CH=="B"]).sum()/tot**2),"loops p",{c+l:(lambda k:round(float((np.sqrt((Nl[:,k]**2).mean(1))>=np.sqrt((R[k]**2).mean())).mean()),3))((CH==c)&np.isin(nn,list(v))) for c in "AB" for l,v in LP.items()},"with model B rank r %.2f random %.2f"%(spearmanr(R,bf_)[0],np.mean([spearmanr(v,bf_)[0] for v in Nl[:300]])))
# density location, against random signs
M=prep(); H=M["hkl"].astype(np.int32); amp=np.sqrt(M["eps"]*M["Sig"]); dbl=np.where(M["cen"],1.,2.); gr=lambda v:np.array(gemmi.ComplexAsuData(CELL,SG,H,(v*dbl*amp*M["phase"]).astype(np.complex64)).transform_f_phi_to_map(sample_rate=3.0),copy=True)
g0=gr(np.ones(len(H))); SH=g0.shape; ORT=np.array(CELL.orth.mat.tolist()); X=np.array([a[4] for a in AT]); fr=(np.array(CELL.frac.mat.tolist())@X.T).T; P=[];I=[]
for s in GO:
    qq=((np.array(s.rot)/24@fr.T).T+np.array(s.tran)/24)%1.
    for tt in np.ndindex(3,3,3): w=qq+np.array(tt)-1; k=((w>-.1)&(w<1.1)).all(1); P.append(w[k]@ORT.T); I.append(np.where(k)[0])
P=np.concatenate(P); I=np.concatenate(I); G_=np.stack(np.meshgrid(*[np.arange(n_)/n_ for n_ in SH],indexing="ij"),-1).reshape(-1,3)@ORT.T; d_,j_=cKDTree(P).query(G_); own=np.where(d_<1.8,ri[I[j_]],-1); ok=own>=0; nv=np.bincount(own[ok],minlength=NR)
def prof(sg=None):
    T=f0.T/f0.gsc[:,None]; e=0
    for k in range(3): r=gr(T[:,k]*(1 if sg is None else sg)).ravel(); e=e+r**2/(r**2).mean()/3
    return np.bincount(own[ok],e[ok],minlength=NR)/np.maximum(nv,1),e
x,e=prof(); y=np.array([prof(rg.choice([-1,1],len(H)))[0] for _ in range(200)]); zz=(x-y.mean(0))/y.std(0); lim=np.percentile(((y-y.mean(0))/y.std(0)).max(1),95); print("density: residues above the search limit %.1f"%lim,[(nm(i),round(float(zz[i]),1)) for i in np.argsort(-zz) if zz[i]>lim],"| power in protein %.2f, 1.8-3.5 A %.2f, beyond %.2f of the mean"%tuple(e[m].mean() for m in (d_<1.8,(d_>=1.8)&(d_<3.5),d_>=3.5)),"variance of components",(f0.T**2).mean(0).round(6),"previous fit",float((pickle.load(open(D0/"k4_d0_all.pkl","rb"))["F"].T**2).sum(1).mean()).__round__(6))

print("density variance: fixed",float((Fo.T**2).sum(1).mean().round(7)),"moving",float((f0.T**2).sum(1).mean().round(7)),"by shell fixed",[(float((Fo.T[M["shell"]==s_]**2).sum(1).mean())*1e6).__round__(0) for s_ in range(NS)],"moving",[(float((f0.T[M["shell"]==s_]**2).sum(1).mean())*1e6).__round__(0) for s_ in range(NS)],"shell d",[round(float(M["dref"][M["shell"]==s_].min()),1) for s_ in range(NS)])
print("fields, moving against fixed solvent: warp overlap %.3f, B overlap %.3f"%(ov(PW[0,"all"],Bw[0][:,Fo.wi].astype(float)@Fo.V[0]),ov(PB[0,"all"],Bb[0][:,Fo.bi-nw]@Fo.V[1])))
print("error per crystal, median: fixed %.5f moving %.5f"%(np.median(Fo.snap.bt),np.median(f0.snap.bt)))
