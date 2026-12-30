"""Ligand crystals on the frozen DMSO model: coefficients, then Tweedie-Stein maps.

The displacement model (rigid, stretch, 4 warp fields) is FROZEN from the 34-native
density-free fit.  Each new crystal gets only its own per-shell scale, solvent and its
coefficients along those frozen fields -- and the coefficients carry a Gaussian prior
taken from the 34 natives, so a ligand cannot hide by pushing a coefficient outside the
range the natives ever reached.  That prior is the manifold restraint.

Maps are computed against the ATOMIC model, not the fitted common amplitude: R1 is 2%
against the latter and 17% against the former, so the fitted common has already absorbed
the density a map is meant to show.
"""
import os,sys; sys.path.insert(0,".")
os.environ.setdefault("KW","4")
import mix
from mix import *
import xjvp, mapiter as mi
import numpy as np, pickle, time, torch
from phridge.contrib.intensity_ll.maps import posterior_moments
from phridge.contrib.intensity_ll.stein import stein_response
t_=lambda x:torch.as_tensor(np.asarray(x,float))
GRD=np.r_[np.linspace(.8,.95,7),np.linspace(.955,.995,17),.9965,.998,.999]
XC=OUT/"xcols"; OUTD=OUT/"lig"; OUTD.mkdir(exist_ok=True)

def basis_and_prior():
    """frozen fields, and the natives' coefficient distribution as a prior"""
    Pb=np.load(XC/"basis.npy")
    FIT=pickle.load(open(OUT/"nodens"/"nodens_all.pkl","rb")); F=FIT["F"]; tr=FIT["tr"]
    cn=np.c_[F.c[:,F.fx], F.al]                     # natives: 24 rigid/stretch + 4 field numbers
    mu=cn.mean(0); C=np.cov(cn.T)
    d=np.diag(C).copy(); C=0.7*C+0.3*np.diag(np.maximum(d,1e-12))   # shrink: 34 crystals, 28 dims
    return Pb,F,mu,C,cn

def cols_for(n,F):
    """projected columns: cached for the new crystals, projected from the full basis for natives"""
    ident=IDS_MIX[n]
    f=XC/("J_%s.npy"%ident)
    if f.exists(): return np.load(f)
    J=np.load(OUT/"lr4"/("J0_%02d.npy"%n),mmap_mode="r")
    return np.c_[np.asarray(J[:,F.fx]),np.asarray(J[:,F.wi],float)@np.asarray(F.V,float)].astype(np.float32)

def fit_one(M,n,Jn,z,gs,mu,Ci,iters=8):
    """per-shell scale, solvent and the 28 coefficients, coefficients under the natives' prior"""
    sh=M["shell"]; ob=M["obs"][:,n]; XX=lam_xx(M); R=np.asarray(M["R0"]).real; nr=R.shape[1]
    D=np.ones(NS); be=np.full(NS,.004); c0=np.zeros(nr); a=mu.copy()
    for it in range(iters):
        off=(R@c0)*gs+Jn@a.astype(np.float32)
        y,w=newton(M,M["Zo"][:,n],M["sZ"][:,n],z,D[sh],be[sh],off+0j); w=np.where(ob,w,0)
        Bn=np.c_[XX*z[:,None],R*gs[:,None],Jn]; sw=np.sqrt(w)
        G=(Bn*w[:,None]).T@Bn; b=(Bn*w[:,None]).T@y
        pri=np.zeros_like(G); pri[NS+nr:,NS+nr:]=Ci
        bb=b.copy(); bb[NS+nr:]-=Ci@(a-mu)
        q=np.linalg.solve(G+pri+1e-6*np.eye(len(G)),bb)
        st=1. if it else .5
        D*=1+np.clip(q[:NS],-.3,.3); c0+=st*q[NS:NS+nr]; a+=st*q[NS+nr:]
    return D,c0,a

def stein_map(M,n,base,gs,off):
    sh=M["shell"]; ob=M["obs"][:,n]; o=np.where(ob)[0]
    e=np.abs(base+off); sh_=sh[o]
    k=np.array([M["Zo"][o,n][sh_==s].mean() for s in range(NS)])[sh_]
    ne=np.array([np.sqrt((e[o][sh_==s]**2).mean()) for s in range(NS)])[sh_]
    ec=e[o]/ne; Z=M["Zo"][o,n]/k; S=M["sZ"][o,n]/k; ce=torch.as_tensor(M["cen"][o])
    ll=np.array([np.bincount(sh_,log_likelihood_normal(t_(ec),t_(np.full(len(o),x)),t_(Z),t_(S),ce).numpy(),NS) for x in GRD])
    sA=GRD[ll.argmax(0)][sh_]
    p=posterior_moments(t_(ec),t_(sA),t_(Z),t_(S),ce)
    c=p.Em_mean.numpy()-sA*ec
    r=stein_response(t_(ec),t_(sA),t_(S),ce,sh_,n_draws=2,seed=n).response.numpy()
    sc=np.sqrt(k)/gs[o]
    out=np.zeros(len(e)); out[o]=c/r*sc
    v=np.maximum(p.I_mean.numpy()-p.E_mean.numpy()**2,1e-12)
    var=np.full(len(e),np.inf); var[o]=v/np.maximum(r,1e-3)**2*sc**2
    f_=np.where(M["cen"],1.,.5)
    return np.nan_to_num(out)*f_, var*f_**2, float(np.median(GRD[ll.argmax(0)])), float(np.median(r))

if __name__=="__main__":
    t0=time.time()
    Pb,F,mu,C,cn=basis_and_prior(); Ci=np.linalg.inv(C)
    M=mix.prepmix(); print("M ready, %d crystals, %.0fs"%(M["Zo"].shape[1],time.time()-t0),flush=True)
    ec=np.asarray(M["ec"]); gs=np.asarray(F.gsc)
    X=np.zeros((len(ec),NM)); V=np.zeros((len(ec),NM)); A=np.zeros((NM,Pb.shape[1])); SA=np.zeros(NM); RR=np.zeros(NM)
    for n in range(NM):
        Jn=cols_for(n,F)
        D,c0,a=fit_one(M,n,Jn,ec,gs,mu,Ci)
        off=(np.asarray(M["R0"]).real@c0)*gs+Jn@a.astype(np.float32)
        x,v,sa,r=stein_map(M,n,ec,gs,off)
        X[:,n]=x; V[:,n]=v; A[n]=a; SA[n]=sa; RR[n]=r
        if n%10==0 or n>=34: print("  %-14s %-8s sigma_A %.3f resp %.3f  %5.0fs"%(IDS_MIX[n],GRP[n],sa,r,time.time()-t0),flush=True)
    pickle.dump(dict(X=X,V=V,A=A,SA=SA,RR=RR,mu=mu,C=C,grp=GRP,ids=IDS_MIX),open(OUTD/"ligmaps.pkl","wb"))
    print("\nsigma_A by group:",{g:round(float(np.median(SA[GRP==g])),3) for g in ("native","ligand","soaked")},flush=True)
    md=np.array([float((a-mu)@Ci@(a-mu)) for a in A])
    print("Mahalanobis of the coefficients (28 dims, chi2 mean 28):",flush=True)
    for g in ("native","ligand","soaked"):
        q=md[GRP==g]; print("  %-8s median %7.1f  min %7.1f  max %7.1f"%(g,np.median(q),q.min(),q.max()),flush=True)
    print("DONE %.0fs"%(time.time()-t0),flush=True)
