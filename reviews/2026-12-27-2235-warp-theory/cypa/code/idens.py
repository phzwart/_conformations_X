"""Where do the density components sit? Cross-validated: components from five native crystals, read on the sixth.
Component maps are cut into regions by distance to the protein; every region is transformed back and its gain on the left-out crystal is measured with motion, scale, B, strain and two modes eliminated."""
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ijoint3 import *
from scipy.spatial import cKDTree
M=prep(); R0,U=nuis(M); FS=np.asarray(shifts(M)); sh=M["shell"]; H=M["hkl"].astype(np.int32); amp=np.sqrt(M["eps"]*M["Sig"]); ph=M["phase"]; cell=gemmi.UnitCell(*dat["3K0N"]["cell"]); sg=gemmi.SpaceGroup("P 21 21 21"); FR=np.array(cell.frac.mat.tolist()); ORT=np.array(cell.orth.mat.tolist()); half=np.random.default_rng(8).random(len(sh))<.5; full=tuple(range(6))
def grid(v): return np.array(gemmi.ComplexAsuData(cell,sg,H,(v*amp*ph).astype(np.complex64)).transform_f_phi_to_map(sample_rate=3.0),copy=True)
g0=grid(np.ones(len(sh))); SH=g0.shape
def back(rho):
    g=gemmi.FloatGrid(np.ascontiguousarray(rho.astype(np.float32)),cell,sg); f=gemmi.transform_map_to_f_phi(g); return np.real(np.asarray(f.get_value_by_hkl(H))*np.conj(ph))/amp
chk=np.random.default_rng(0).normal(size=len(sh)); print("round trip error",abs(back(grid(chk))-chk).max(),"grid",SH,flush=True)
XA=np.array([a[4] for a in A0]); RA=np.array([a[0] for a in A0])
def dist(X):
    f=(FR@X.T).T; P=[]; I=[]
    for o in GO:
        q=(np.array(o.rot)/24@f.T).T+np.array(o.tran)/24; q0=q%1.
        for t in np.ndindex(3,3,3):
            w=q0+np.array(t)-1; k=((w>-.13)&(w<1.13)).all(1); P.append(w[k]@ORT.T); I.append(np.arange(len(X))[k])
    P=np.concatenate(P); I=np.concatenate(I); G=np.stack(np.meshgrid(*[np.arange(n)/n for n in SH],indexing="ij"),-1).reshape(-1,3)@ORT.T; d,i=cKDTree(P).query(G,workers=2); return d.reshape(SH),I[i].reshape(SH)
DI,NI=dist(XA); REG={"protein (<1.6 A)":DI<1.6,"first shell (1.6-3.5 A)":(DI>=1.6)&(DI<3.5),"beyond 3.5 A":DI>=3.5}; print("volume",{k:round(float(v.mean()),3) for k,v in REG.items()},flush=True)
rng=np.random.default_rng(5); RP=[]
while len(RP)<6:
    q=np.linalg.qr(rng.normal(size=(3,3)))[0]; q*=np.sign(np.linalg.det(q)); d,_=dist((XA-XA.mean(0))@q.T+ORT@rng.random(3)); RP.append([d<1.6,(d>=1.6)&(d<3.5),d>=3.5])
print("random placements, volume",[[round(float(m.mean()),2) for m in r] for r in RP],flush=True)
def setup(n,lab="fr"):
    tr=tuple(x for x in full if x!=n); o=pickle.load(open(path(lab,tr,"Q2_K0"),"rb")); F=FitBox(o["F"]); q3=pickle.load(open(path(lab,tr,"Q2_K3"),"rb")); F3=FitBox(q3["F"]); R2=np.c_[R0,FS@STR.T,FS@o["Phi"].T]; Z=Zof(M,lab)[:,n]; v=o["lo"][n]; c=np.mean([x[2] for x in v],0); D_=np.mean([x[3] for x in v],0)[sh]; b=np.mean([x[4] for x in v],0)[sh]; off=(U[:,n]+R2@c)*F.gsc
    ce=L.Cells(np.arange(len(sh)),np.zeros(len(sh),int),Z,np.maximum(M["sZ"][:,n],1e-6),M["cen"],sh,np.array([0]),np.arange(len(sh)),np.array([0]),1,1); _,g,h=L.cell_loglik(F.z,(D_,b,off.real,off.imag),ce,derivs=2); w=np.maximum(-h,1e-3); y=np.clip(g/w,-3,3); w=1/(1/w+F.cov[:,0,0]); X=np.zeros((len(sh),10)); X[np.arange(len(sh)),sh]=F.z; dz=F3.z/F3.gsc*F.gsc-F.z
    return y,w,np.c_[X,R2.real*F.gsc[:,None]],F.gsc,F3.T/F3.gsc[:,None],dz
def lin(y,w,N,C):
    e=np.zeros(len(y)); co=[]
    for x,t in((half,~half),(~half,half)):
        def fit(A): s=w[x][:,None]*A[x]; G=A[x].T@s; return np.linalg.solve(G+1e-7*np.eye(len(G))*np.trace(G)/len(G),s.T@y[x])
        b0=fit(N); A=np.c_[N,C]; b1=fit(A); r0=y[t]-N[t]@b0; r1=y[t]-A[t]@b1; v=(w[t]*r0**2).mean(); e[t]=w[t]*(r0**2-r1**2)/2/v; co.append(b1[-C.shape[1]:])
    return e,co
if __name__=="__main__":
    out={}
    for n in full:
        y,w,N,gs,T,dz=setup(n); g=gs[:,None]; e,co=lin(y,w,N,T*g); r=dict(total=e.mean(),shell=[float(e[sh==s].mean()) for s in range(10)],co=co); mp=[grid(T[:,k]) for k in range(3)]
        def cut(ms): return np.array([back(m*ms) for m in mp]).T
        TT={k:cut(v) for k,v in REG.items()}; pw=np.array([(w[:,None]*(v*g)**2).sum() for v in TT.values()]); r["power"]=(pw/(w[:,None]*(T*g)**2).sum()).tolist()
        for k,v in TT.items(): r[k]=lin(y,w,N,v*g)[0].mean()
        r["random"]=[[lin(y,w,N,cut(m)*g)[0].mean() for m in q] for q in RP]
        # weights of the five crystals alone: how much is a re-weighted mean?
        out[n]=r; print(WT6[n],"gain %.4f"%r["total"],"by shell",np.round(r["shell"],3).tolist(),"| region gains",{k:round(float(r[k]),4) for k in REG},"power",np.round(r["power"],2).tolist(),"| random placement mean",np.mean(r["random"],0).round(4).tolist(),"sd",np.std(r["random"],0).round(4).tolist(),flush=True)
    pickle.dump(out,open(OUT/"dens_region.pkl","wb")); m=lambda k:np.mean([out[n][k] for n in full]); print("MEAN total %.4f"%m("total"),{k:round(float(m(k)),4) for k in REG},"random",np.mean([out[n]["random"] for n in full],(0,1)).round(4).tolist(),"placement range",np.array([out[n]["random"] for n in full]).mean(0).round(4).tolist())
