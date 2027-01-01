"""Delete-one-fold jackknife of the common mean, and what appending its modes brings.

The six fold fits each estimate the common value z without one sixth of the crystals. Their spread is
the delete-d jackknife covariance of z; its leading eigenvectors are the wobble modes. The modes are
appended to each held-out crystal's model as components with unit-variance coefficients, exactly as the
paper's Method described, and the held-out predictive likelihood is scored with and without them.

One-sided by construction. A crystal in fold k is scored against modes built from all six fold fits, and
only fit k omits that crystal, so its own data shaped five of the six vectors whose spread it is scored
against. The leak can only flatter the modes. A null or negative result is therefore conclusive against
them; a positive one would need the nested jackknife, six refits within each fold fit, before it could
be believed."""
import os; os.environ.setdefault("KW","3"); os.environ.setdefault("KB","3")
import numpy as np, pickle, json, time
import bf
from bf import *

t0=time.time()
M=prep(); M["U"]=M["U"]*0
lab,J=setup(0); tt,fx,wi,bi=bf.rows(lab)
bf.LW=np.array([int(tt[i][-1]) for i in wi]); bf.LB=np.array([int(tt[i][-1]) for i in bi])
print("columns ready %.0fs"%(time.time()-t0),flush=True)
from mac import Box

Z=[]; Fs={}
for k in range(6):
    f=DD/("k33_d0_%d.pkl"%k)
    Zf=pickle.load(open(f,"rb")); Fs[k]=(Zf["F"],Zf["te"]); Z.append(np.asarray(Zf["F"].z).copy())
Z=np.array(Z)                      # 6 x nrefl, the common value of each fold fit
print("z",Z.shape,Z.dtype,"| snap cov",Fs[0][0].snap.cov.shape,flush=True)
g=len(Z); zbar=Z.mean(0); Dz=Z-zbar
scale=np.sqrt((g-1)/g)             # delete-one-group jackknife scaling
Wfull=Dz*scale
C=Wfull@Wfull.T                    # 6 x 6 gram
w,U=np.linalg.eigh(C); o=np.argsort(w)[::-1]; w=w[o]; U=U[:,o]
keep=int(np.searchsorted(np.cumsum(w)/w.sum(), .9)+1)
W=(Wfull.T@U[:,:keep])/np.sqrt(np.maximum(w[:keep],1e-30))     # nrefl x keep, orthonormal
W=W*np.sqrt(np.maximum(w[:keep],1e-30))                         # scaled to the jackknife spread
print("modes kept %d of %d, energy %.3f"%(keep,g,np.cumsum(w)[keep-1]/w.sum()),flush=True)
print("wobble rms per reflection %.5f"%np.sqrt((W**2).sum(1).mean()),flush=True)
print("common value rms %.5f, so wobble is %.2f per cent of it"
      %(np.sqrt((zbar**2).mean()), 100*np.sqrt((W**2).sum(1).mean())/np.sqrt((zbar**2).mean())),flush=True)

rows={}
for k in range(6):
    F,te=Fs[k]
    Rr=F.fx[F.isr]; oth=F.fx[~F.isr]; S=oth[:-1]; mo=oth[-1:]
    sn=F.snap
    nref=len(sn.z); Kw=W.shape[1]
    cov2=np.zeros((nref,1+Kw,1+Kw)); cov2[:,0,0]=sn.cov[:,0,0]
    Fw=Box(**{**sn.__dict__,"T":W.astype(np.float64),"cov":cov2})
    for n in te:
        Jn=J[n]; Wc=Jn[:,F.wi]; Bc=Jn[:,F.bi]; U0=np.zeros(len(Jn),complex)
        X=np.concatenate([Jn[:,Rr],Jn[:,S],Wc@F.V[0][:,:KW].astype(np.float32),Jn[:,mo],
                          Bc@F.V[1][:,:KB].astype(np.float32)],1).astype(np.float32)
        v=np.array([.1**2]*len(Rr)+F.vs[:-1].tolist()+[1.]*KW+[F.vs[-1]]+[1.]*KB)
        a0,_=score2(M,sn,n,X,np.diag(v),0,U0)
        a1,_=score2(M,Fw,n,X,np.diag(v),Kw,U0)
        rows[IDS[n]]=dict(fold=k,without=float(a0),with_modes=float(a1),delta=float(a1-a0))
        print("  %s  without %.4f  with %.4f  delta %+.5f  %.0fs"
              %(IDS[n],a0,a1,a1-a0,time.time()-t0),flush=True)
        json.dump(rows,open(DD/"wobble_modes.json","w"),indent=1)
d=np.array([r["delta"] for r in rows.values()])
print("\n=== %d crystals, %d wobble modes ==="%(len(d),W.shape[1]))
print("change in held-out predictive log-likelihood per observation: median %+.5f, mean %+.5f, improved %d/%d"
      %(np.median(d),d.mean(),int((d>0).sum()),len(d)),flush=True)
