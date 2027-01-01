"""Prior-predictive: score each held-out crystal with its field coefficients integrated out under Psi.

The paper's two Table 1 rows both fit the held-out crystal's own coefficients, so neither tests Psi.
Here the field coefficients are never fitted for the scored crystal: they stay at zero and their prior
variance enters the predictive variance, so the only thing carrying the fields is Psi itself. Nuisances
(scale, overall B, solvent) are still fitted on the crystal's first half, as any model needs."""
import os; os.environ.setdefault("KW","3"); os.environ.setdefault("KB","3")
import numpy as np, pickle, json, inspect, time
import bf
from bf import *
exec(inspect.getsource(score2).replace("def score2","def coef")
     .replace("Cs.append((c,a.copy()))",
              "Cs.append((c.copy(),c0.copy(),be.copy(),D.copy(),vv.copy(),x.copy(),r,e))"))

t0=time.time(); M=prep(); M["U"]=M["U"]*0
lab,J=setup(0); tt,fx,wi,bi=bf.rows(lab)
bf.LW=np.array([int(tt[i][-1]) for i in wi]); bf.LB=np.array([int(tt[i][-1]) for i in bi])
sh=M["shell"]; out={}
print("columns ready %.0fs"%(time.time()-t0),flush=True)

for k in range(6):
    f=DD/("k33_d0_%d.pkl"%k)
    if not f.exists(): continue
    Z=pickle.load(open(f,"rb")); F=Z["F"]; te=Z["te"]
    Rr=F.fx[F.isr]; oth=F.fx[~F.isr]; S=oth[:-1]; mo=oth[-1:]
    for n in te:
        Jn=J[n]; W=Jn[:,F.wi]; Bc=Jn[:,F.bi]; U0=np.zeros(len(Jn),complex)
        Xw=(W@F.V[0][:,:KW].astype(np.float32)); Xb=(Bc@F.V[1][:,:KB].astype(np.float32))
        Xn=np.concatenate([Jn[:,Rr],Jn[:,S],Jn[:,mo]],1).astype(np.float32)   # nuisance geometry
        vn=np.array([.1**2]*len(Rr)+F.vs[:-1].tolist()+[F.vs[-1]])
        Xf=np.concatenate([Xw,Xb],1).astype(np.float32)                      # the shared fields
        vf=np.array([1.]*KW+[1.]*KB)                                         # Psi, standardised
        Xall=np.concatenate([Jn[:,Rr],Jn[:,S],Xw,Jn[:,mo],Xb],1).astype(np.float32)
        vall=np.array([.1**2]*len(Rr)+F.vs[:-1].tolist()+[1.]*KW+[F.vs[-1]]+[1.]*KB)
        gs=F.snap.gsc; Zn,sn=M["Zo"][:,n],M["sZ"][:,n]

        b_,_ = score2(M,F.snap,n,np.zeros((len(Jn),1),np.float32),np.zeros((1,1)),0,U0)  # baseline
        r_,_ = score2(M,F.snap,n,Xall,np.diag(vall),0,U0)                                # fitted
        # nuisances fitted without the fields, then the fields carried by Psi alone
        _,St = coef(M,F.snap,n,Xn,np.diag(vn),0,U0)
        Xfg=Xf*gs[:,None].astype(np.float32); Xng=Xn*gs[:,None].astype(np.float32)
        E=[]
        for (c,c0,be,D,vv,x,r,e) in St:
            off=(M["R0"]@c0)*gs + Xng@c.astype(np.float32)
            vprior = (Xfg.astype(np.float64)**2) @ vf                # Var of the in-phase offset under Psi
            sd=np.sqrt(np.maximum(vv+vprior,1e-12))
            E.append(loglik(M,Zn,sn,x,sd,D[sh],be[sh]+D[sh]**2*vprior,off.real,off.imag,e).mean())
        p_=float(np.mean(E))
        out[IDS[n]]=dict(fold=k,base=b_,fitted=r_,prior_pred=p_)
        print("  %s  base %.4f | fitted %+.4f | prior-predictive %+.4f   %.0fs"
              %(IDS[n],b_,r_-b_,p_-b_,time.time()-t0),flush=True)
        json.dump(out,open(DD/"prior_predictive.json","w"),indent=1)

gf=np.array([v["fitted"]-v["base"] for v in out.values()])
gp=np.array([v["prior_pred"]-v["base"] for v in out.values()])
print("\n=== %d crystals ==="%len(out))
print("  fitted coefficients   median %+.4f   improved %d/%d"%(np.median(gf),(gf>0).sum(),len(gf)))
print("  integrated out (Psi)  median %+.4f   improved %d/%d"%(np.median(gp),(gp>0).sum(),len(gp)))
print("  share of the fitted gain that Psi alone delivers: %.1f%%"%(100*np.median(gp)/np.median(gf)))
