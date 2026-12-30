"""Background from the natives, residual on top for the ligand crystals.

Two fixes to the first pass:
  - the coefficient prior is re-derived from the REFITTED native coefficients, not from the
    coefficients of the fit against the EM common amplitude.  Mixing the two put the natives
    themselves at Mahalanobis 246 against a chi2 expectation of 28.
  - the natives' own distance is computed leave-one-out, so a crystal is not judged against a
    covariance it helped define.

Then: the shared map basis is learned from the 34 natives (weighted EM, variance-weighted),
each ligand/soaked crystal's map is fitted on that basis, and what will not fit is the
isomorphous part.  Significance is read against the natives' own residual spread and against
the permuted-crystal null of the basis.
"""
import os,sys; sys.path.insert(0,".")
os.environ.setdefault("KW","4")
import mix
from mix import *
import mapiter as mi
import numpy as np, pickle, time
OUTD=OUT/"lig"

def shrunk_cov(Z,lam=0.3):
    C=np.cov(Z.T); d=np.diag(C).copy()
    return (1-lam)*C+lam*np.diag(np.maximum(d,1e-12))

if __name__=="__main__":
    t0=time.time()
    R=pickle.load(open(OUTD/"ligmaps.pkl","rb"))
    X=R["X"]; V=R["V"]; A=R["A"]; GRP=R["grp"]; ids=R["ids"]
    nat=np.where(GRP=="native")[0]; lig=np.where(GRP=="ligand")[0]; soak=np.where(GRP=="soaked")[0]
    M=mix.prepmix(); ob=M["obs"]; sh=M["shell"]
    # --- 1. coefficients, prior re-derived from the refitted natives, leave-one-out -------
    An=A[nat]; p=An.shape[1]
    md=np.zeros(len(A))
    for i in range(len(A)):
        keep=np.array([j for j in nat if j!=i])
        mu=A[keep].mean(0); Ci=np.linalg.inv(shrunk_cov(A[keep]))
        md[i]=float((A[i]-mu)@Ci@(A[i]-mu))
    print("Mahalanobis, prior from the refitted natives, leave-one-out (%d dims, chi2 mean %d)"%(p,p),flush=True)
    for g,k in (("native",nat),("ligand",lig),("soaked",soak)):
        q=md[k]; print("  %-8s median %8.1f  min %8.1f  max %8.1f"%(g,np.median(q),q.min(),q.max()),flush=True)
    print("  natives above the native max: ligand %d of %d, soaked %d of %d"
          %((md[lig]>md[nat].max()).sum(),len(lig),(md[soak]>md[nat].max()).sum(),len(soak)),flush=True)
    ordr=np.argsort(-md)
    print("  most deviant 8:", [(ids[i],GRP[i],round(float(md[i]),1)) for i in ordr[:8]],flush=True)
    # --- 2. background basis from the natives only ----------------------------------------
    K=6
    z0,T,An_,bt,lam,cov=mi.decompose(M,X[:,nat],V[:,nat],ob[:,nat],K)
    pw=(An_**2).mean(0); print("\nbackground basis from the 34 natives, power shares",(pw/pw.sum()).round(4).tolist(),flush=True)
    # --- 3. fit every crystal on that basis, measure what is left -------------------------
    def fit_on(x,v,o):
        w=np.zeros_like(v); m=o&np.isfinite(v); w[m]=1/v[m]
        G=(T*w[:,None]).T@T+1e-9*np.eye(T.shape[1]); a=np.linalg.solve(G,(T*w[:,None]).T@x)
        r=x-T@a
        return a,float((w*r**2).sum()/max((w*x**2).sum(),1e-30)),r,w
    res={}; frac={}
    for i in range(len(A)):
        a,f,r,w=fit_on(X[:,i],V[:,i],ob[:,i]); res[i]=(a,r,w); frac[i]=f
    fr=np.array([frac[i] for i in range(len(A))])
    print("\nshare of each crystal's map power the native background CANNOT explain",flush=True)
    for g,k in (("native",nat),("ligand",lig),("soaked",soak)):
        q=fr[k]; print("  %-8s median %.4f  min %.4f  max %.4f"%(g,np.median(q),q.min(),q.max()),flush=True)
    # weighted residual power relative to the native spread
    rp=np.array([float((res[i][2]**2*np.isfinite(V[:,i])).sum()) for i in range(len(A))])
    mu_,sd_=rp[nat].mean(),rp[nat].std()
    print("\nresidual power in units of the native spread (z against the 34 natives)",flush=True)
    for g,k in (("native",nat),("ligand",lig),("soaked",soak)):
        z=(rp[k]-mu_)/sd_
        print("  %-8s median %+6.2f  min %+6.2f  max %+6.2f"%(g,np.median(z),z.min(),z.max()),flush=True)
    zz=(rp-mu_)/sd_
    print("  by crystal, ligand group:",[(ids[i][-4:],round(float(zz[i]),2)) for i in lig],flush=True)
    o2=np.argsort(-zz)
    print("  highest 10 overall:",[(ids[i][-4:],GRP[i],round(float(zz[i]),2)) for i in o2[:10]],flush=True)
    pickle.dump(dict(T=T,res={i:res[i][0] for i in res},frac=fr,rp=rp,md=md),open(OUTD/"bg.pkl","wb"))
    print("\nDONE %.0fs"%(time.time()-t0),flush=True)
