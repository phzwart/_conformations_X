"""Do the series' shared map components explain P0577's residual map, or do the lobes survive?

The six background components were learned from the 34 natives by weighted EM and are
orthogonal.  P0577's map is fitted on them; the fitted part and what is left are mapped
separately, and both are read at the three sites where the rotamer geometry matched.

If a lobe lives in the fitted part, the series already describes it.  If it survives into
the leftover, the series does not, and it is genuinely outside what the natives share.
"""
import os,sys; sys.path.insert(0,".")
os.environ.setdefault("KW","4")
import mix
from mix import *
import numpy as np, gemmi, pickle
from scipy.spatial import cKDTree
SITES={"A131 CD1":("A",131,"CD1"),"A132 CZ":("A",132,"CZ"),"A156 CD2":("A",156,"CD2"),
       "A156 CB":("A",156,"CB"),"A130 O":("A",130,"O"),"A131 CB":("A",131,"CB"),
       "A132 CB":("A",132,"CB")}
if __name__=="__main__":
    R=pickle.load(open(OUT/"lig"/"ligmaps.pkl","rb")); B=pickle.load(open(OUT/"lig"/"bg.pkl","rb"))
    X=R["X"]; V=R["V"]; GRP=R["grp"]; ids=list(R["ids"]); T=B["T"]
    n=ids.index("UCSF-P0577")
    M=mix.prepmix(); ob=M["obs"]; H=M["hkl"].astype(np.int32); ph=M["phase"]
    amp=np.sqrt(M["eps"]*M["Sig"])
    FR=np.array(CELL.frac.mat.tolist()); ORT=np.array(CELL.orth.mat.tolist())
    mk=lambda v: np.array(gemmi.ComplexAsuData(CELL,SG,H,(v*amp*ph).astype(np.complex64))
                          .transform_f_phi_to_map(sample_rate=3.),copy=True)
    # fit P0577 on the native background, with the same inverse-variance weights
    x=X[:,n]; v=V[:,n]; o=ob[:,n]&np.isfinite(v)
    w=np.zeros_like(v); w[o]=1/v[o]
    G=(T*w[:,None]).T@T+1e-9*np.eye(T.shape[1]); a=np.linalg.solve(G,(T*w[:,None]).T@x)
    fit=T@a; rest=x-fit
    pw=lambda q: float((w*q**2).sum())
    print("UCSF-P0577 against the six native background components",flush=True)
    print("  weighted power: total %.4g, explained %.4g (%.1f%%), left %.4g (%.1f%%)"
          %(pw(x),pw(fit),100*pw(fit)/pw(x),pw(rest),100*pw(rest)/pw(x)),flush=True)
    print("  correlation of the map with its fitted part: %.4f"%np.corrcoef(x[o],fit[o])[0,1],flush=True)
    print("  coefficients on the six components: %s"%np.round(a,4).tolist(),flush=True)
    # how far outside the natives' own coefficients does P0577 sit on this basis?
    nat=np.where(GRP=="native")[0]; A=[]
    for k in nat:
        xk=X[:,k]; vk=V[:,k]; ok=ob[:,k]&np.isfinite(vk); wk=np.zeros_like(vk); wk[ok]=1/vk[ok]
        Gk=(T*wk[:,None]).T@T+1e-9*np.eye(T.shape[1]); A.append(np.linalg.solve(Gk,(T*wk[:,None]).T@xk))
    A=np.array(A); zc=(a-A.mean(0))/A.std(0,ddof=1)
    print("  those coefficients as z against the 34 natives: %s"%np.round(zc,2).tolist(),flush=True)
    # maps
    mfull=mk(x); mfit=mk(fit); mres=mk(rest)
    Mn=np.stack([mk(X[:,k]) for k in nat]); mu=Mn.mean(0)
    s0=Mn.std(0,ddof=1); sd=np.maximum(s0,np.percentile(s0,25))
    SH=np.array(mfull.shape)
    print("\n  map sd: full %.4g, fitted part %.4g, leftover %.4g"%(mfull.std(),mfit.std(),mres.std()),flush=True)
    # read all three at the sites, plus the z of the leftover against the natives' leftover
    Rn=[]
    for k in nat:
        xk=X[:,k]; vk=V[:,k]; ok=ob[:,k]&np.isfinite(vk); wk=np.zeros_like(vk); wk[ok]=1/vk[ok]
        Gk=(T*wk[:,None]).T@T+1e-9*np.eye(T.shape[1]); ak=np.linalg.solve(Gk,(T*wk[:,None]).T@xk)
        Rn.append(mk(xk-T@ak))
    Rn=np.stack(Rn); mur=Rn.mean(0); sdr=np.maximum(Rn.std(0,ddof=1),np.percentile(Rn.std(0,ddof=1),25))
    byres={}
    for i,at in enumerate(AT): byres.setdefault((at[0],at[1]),{})[at[2]]=np.asarray(at[4],float)
    print("\n%-10s %10s %10s %10s %10s %10s"%("site","full sd","fitted sd","left sd","z full","z left"),flush=True)
    for lbl,(ch,num,an) in SITES.items():
        p=byres[(ch,num)][an]; f_=(FR@p)%1.
        # sample the maps at the nearest grid point to the atom
        gi=tuple(np.round(f_*SH).astype(int)%SH)
        zf=(mfull[gi]-mu[gi])/sd[gi]; zl=(mres[gi]-mur[gi])/sdr[gi]
        print("%-10s %10.2f %10.2f %10.2f %10.1f %10.1f"
              %(lbl,mfull[gi]/mfull.std(),mfit[gi]/mfull.std(),mres[gi]/mfull.std(),zf,zl),flush=True)
    print("\n  (sd columns are in units of the FULL map's sd, so fitted + left = full)",flush=True)
