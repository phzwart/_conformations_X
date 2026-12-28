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
for c in "AB": m_=CH==c; print("molecule",c); test("ADP-ribose site",m_&np.isin(nn,site)); test("phosphate loop 126-132",m_&(nn>=126)&(nn<=132)); test("glycine loop 45-50",m_&(nn>=45)&(nn<=50)); test("loop 98-106",m_&(nn>=98)&(nn<=106)); test("residues 68-76",m_&(nn>=68)&(nn<=76)); test("packing contacts",m_&con); test("first 9 and last 5",m_&((nn<=9)|(nn>=165)))
for l,v in (("model B factor",bf),("contacts",con*1.)):
    x=spearmanr(R["z0"],v)[0]; y=np.array([spearmanr(u,v)[0] for u in Nul[:1000]]); print(l,"rank r %.2f, random %.2f (%.2f to %.2f) p %.3f"%(x,y.mean(),*np.percentile(y,[2.5,97.5]),(y>=x).mean()))
print("contact residues A",[int(nn[i]) for i in range(NR) if con[i] and CH[i]=="A"],"B",[int(nn[i]) for i in range(NR) if con[i] and CH[i]=="B"])
# same residues in both molecules?
com=[(RI["A",n],RI["B",n]) for n in range(3,170) if ("A",n) in RI and ("B",n) in RI]; i,j=np.array(com).T; x=np.corrcoef(R["z0"][i],R["z0"][j])[0,1]; y=np.array([np.corrcoef(v[i],v[j])[0,1] for v in Nul]); print("size profile, molecule A against B r %.2f, random %.2f (97.5%% %.2f)"%(x,y.mean(),np.percentile(y,97.5)),"share of the movement in B %.2f"%((R["z0"][CH=="B"]**2*cnt[CH=="B"]).sum()/tot**2))
PR=lambda v:(v**2*cnt).sum()**2/((v**4*cnt).sum()*cnt.sum()); y=np.array([PR(v) for v in Nul]); print("share of atoms taking part %.2f, random %.2f (%.2f-%.2f)"%(PR(R["z0"]),y.mean(),*np.percentile(y,[2.5,97.5])))
np.savez(DD/"loc.npz",R=R["z0"],z=z,Z=Z,nul95=pt)
