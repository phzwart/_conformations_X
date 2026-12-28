import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from iw import *
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
B={d:fields(d) for d in (0,1)}; ri=np.array([RI[(a[0],a[1])] for a in AT]); cnt=np.bincount(ri,minlength=NR); wl=np.array([l[0].startswith("level") for l in B[0][1]])
def perres(Phi): e=(Phi.reshape(NA,3,-1)**2).sum((1,2)); return np.sqrt(np.bincount(ri,e,minlength=NR)/cnt)   # rotation-invariant size of the plane of shared fields
F={}; 
for k in ("z0","r0","r1"):
    for f in ("all",0,1,2,3,4,5):
        G=pickle.load(open(DD/("%s_%s.pkl"%(k,f)),"rb"))["F"]; d=int(k[1]); w=np.array([l[0].startswith("level") for l in B[d][1]]); F[k,f]=(perres(B[d][0][:,w]@G.pri.V),G)
R={k:F[k,"all"][0] for k in ("z0","r0","r1")}; print("profile r between fits",{a+b:round(float(np.corrcoef(R[a],R[b])[0,1]),2) for a,b in (("z0","r0"),("z0","r1"),("r0","r1"))},"folds against all, z0",[round(float(np.corrcoef(R["z0"],F["z0",f][0])[0,1]),2) for f in range(6)])
G=F["z0","all"][1]; W=B[0][0][:,wl]; rg=np.random.default_rng(1); sc=np.sqrt(G.pri.k2)[G.pri.lev]; tot=np.sqrt((R["z0"]**2*cnt).sum())
Nul=np.array([(lambda v:v*tot/np.sqrt((v**2*cnt).sum()))(perres(W@(rg.normal(size=(wl.sum(),2))*sc[:,None]))) for _ in range(2000)]); z=(R["z0"]-Nul.mean(0))/Nul.std(0); mx=((Nul-Nul.mean(0))/Nul.std(0)).max(1); thr=np.percentile(mx,95); print("shared-plane size per residue, median %.4f max %.4f A; look-elsewhere 5%% limit z %.1f, largest z %.1f (p %.3f)"%(np.median(R["z0"]),R["z0"].max(),thr,z.max(),(mx>=z.max()).mean()))
name=lambda i:"%s%d"%RES[i]; print("above the limit",[(name(i),round(float(z[i]),1),round(float(1000*R["z0"][i]),1)) for i in np.where(z>thr)[0]]); q=np.argsort(-R["z0"])[:30]; print("largest 30 residues",sorted([name(i) for i in q],key=lambda t:(t[0],int(t[1:]))),"of which in the top 30 of r0, r1",[len(set(q)&set(np.argsort(-R[k])[:30])) for k in ("r0","r1")])
pt=np.percentile(Nul,95,0); st=np.array([F["z0",f][0]>0 for f in range(6)])
# segments: sliding window of 5, look-elsewhere guarded
def seg(v): 
    o=np.full(NR,np.nan)
    for i in range(NR):
        j=[RI.get((RES[i][0],RES[i][1]+d)) for d in range(-2,3)]
        if None not in j: o[i]=np.sqrt((v[j]**2).mean())
    return o
S=seg(R["z0"]); SN=np.array([seg(v) for v in Nul[:1000]]); mu,sd=np.nanmean(SN,0),np.nanstd(SN,0); Z=(S-mu)/sd; mz=np.nanmax((SN-mu)/sd,1); t5=np.percentile(mz,95); print("windows of five: limit %.1f, largest %.1f, above"%(t5,np.nanmax(Z)),[(name(i),round(float(Z[i]),1)) for i in np.where(Z>t5)[0]]); print("strongest windows",[(name(i),round(float(Z[i]),1)) for i in np.argsort(-np.nan_to_num(Z,nan=-9))[:14]])
# known groups
bf=np.array([np.mean([a[5] for a in AT if (a[0],a[1])==r]) for r in RES]); X=np.array([a[4] for a in AT]); fr=(np.array(CELL.frac.mat.tolist())@X.T).T; near=np.zeros(NA,bool); O=np.array(CELL.orth.mat.tolist())
for c in "AB":
    me=np.array([a[0]==c for a in AT]); oth=[]
    for g in GO:
        f=(np.array(g.rot)/24@fr.T).T+np.array(g.tran)/24
        for s in np.ndindex(5,5,5):
            sh=np.array(s)-2; idn=(g.triplet()=="x,y,z") and (sh==0).all(); y=(f+sh)@O.T
            if idn: y=y[~me]
            k=((y>X[me].min(0)-5)&(y<X[me].max(0)+5)).all(1); oth.append(y[k])
    near[me]=cKDTree(np.concatenate(oth)).query(X[me])[0]<4.
con=np.bincount(ri,near,minlength=NR)>0; site=[22,23,24,38,40,44,45,46,47,48,49,50,52,125,126,127,128,129,130,131,132,154,155,156,157,160]; nn=np.array([r[1] for r in RES])
def test(l,k):
    a=lambda v:np.sqrt((v[k]**2).mean()/(v**2).mean()); x=a(R["z0"]); y=np.array([a(v) for v in Nul]); print("  %-34s n %3d size relative to mean %.2f, random %.2f (%.2f-%.2f), p high %.3f low %.3f"%(l,k.sum(),x,y.mean(),*np.percentile(y,[2.5,97.5]),(y>=x).mean(),(y<=x).mean()))

LP={"Lys102 loop 99-105":range(99,106),"Ile131 loop 128-134":range(128,135),"Phe156 loop 154-160":range(154,161)}
for c in ("A","B","AB"):
    m_=np.isin(CH,list(c)); print("warp, molecule",c)
    for l,r in LP.items(): test(l,m_&np.isin(nn,list(r)))
    test("three loops together",m_&np.isin(nn,sum([list(r) for r in LP.values()],[])))
# density components: power near the same residues, against maps with random signs
from scipy.spatial import cKDTree
M=prep(); H=M["hkl"].astype(np.int32); amp=np.sqrt(M["eps"]*M["Sig"]); dbl=np.where(M["cen"],1.,2.)
gr=lambda v:np.array(gemmi.ComplexAsuData(CELL,SG,H,(v*dbl*amp*M["phase"]).astype(np.complex64)).transform_f_phi_to_map(sample_rate=3.0),copy=True)
g0=gr(np.ones(len(H))); SH=g0.shape; ORT=np.array(CELL.orth.mat.tolist()); P=[];I=[]
for g in GO:
    q=((np.array(g.rot)/24@fr.T).T+np.array(g.tran)/24)%1.
    for t in np.ndindex(3,3,3): w=q+np.array(t)-1; k=((w>-.1)&(w<1.1)).all(1); P.append(w[k]@ORT.T); I.append(np.where(k)[0])
P=np.concatenate(P); I=np.concatenate(I); X_=np.stack(np.meshgrid(*[np.arange(n)/n for n in SH],indexing="ij"),-1).reshape(-1,3)@ORT.T; d_,j_=cKDTree(P).query(X_); own=np.where(d_<1.8,ri[I[j_]],-1); ok=own>=0; nv=np.bincount(own[ok],minlength=NR)
def prof(F,sg=None):
    T=np.asarray(F.T,float)/F.gsc[:,None]; e=0
    for k in range(3): r=gr(T[:,k]*(1 if sg is None else sg)).ravel(); e=e+r**2/(r**2).mean()/3
    return np.bincount(own[ok],e[ok],minlength=NR)/np.maximum(nv,1)
rr=np.random.default_rng(3)
for k in ("z0","r0"):
    F_=F[k,"all"][1]; x=prof(F_); y=np.array([prof(F_,rr.choice([-1,1],len(H))) for _ in range(200)]); zz=(x-y.mean(0))/y.std(0); mz=((y-y.mean(0))/y.std(0)).max(1); lim=np.percentile(mz,95); print("density",k,"power per residue: limit z %.1f; above"%lim,[(name(i),round(float(zz[i]),1)) for i in np.argsort(-zz) if zz[i]>lim])
    for c in "AB":
        for l,r in list(LP.items())+[("ADP-ribose site",site)]:
            q=(CH==c)&np.isin(nn,list(r)); a=lambda v:(v[q]*nv[q]).sum()/nv[q].sum(); ys=np.array([a(v) for v in y]); print("   %s %-22s power %.2f, random signs %.2f (97.5%% %.2f) p %.3f"%(c,l,a(x),ys.mean(),np.percentile(ys,97.5),(ys>=a(x)).mean()))
