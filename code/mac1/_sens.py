"""Sensitivity of the held-out likelihood gain to displacement amplitude, against R and R-free.

The likelihood is an intensity likelihood, so the R comparison is made on intensities as well as
amplitudes, and on strong data, where an amplitude from sqrt(I) is sound. Weak and negative
intensities are kept in the likelihood, which handles them, and dropped from the R-factors, which
cannot. The fitted state of the final layer (rigid + strain + KW warp + molecule + KB modifier) is
held; only the warp coefficient block is scaled by t. No refit at each t: a refit would absorb it."""
import os; os.environ.setdefault("KW","3"); os.environ.setdefault("KB","3")
import numpy as np, pickle, time, json, inspect
import bf
from bf import *

exec(inspect.getsource(score2).replace("def score2","def coef")
     .replace("Cs.append((c,a.copy()))",
              "Cs.append((c.copy(),c0.copy(),a.copy(),be.copy(),D.copy(),vv.copy(),x.copy(),r,e))"))

TG = np.array([0.,.1,.2,.3,.4,.5,.6,.7,.8,.9,1.,1.25,1.5,2.,3.])
CUTS = [("all",0.),("i2",2.),("i3",3.)]          # I/sigma floors for the R-factors

def _R(o,c,sh,NSh):
    """per-shell-scaled R over the given values"""
    num=den=0.
    for s in range(NSh):
        m=sh==s
        if m.sum()<5: continue
        k=(o[m]*c[m]).sum()/max((c[m]*c[m]).sum(),1e-30)
        num+=np.abs(o[m]-k*c[m]).sum(); den+=np.abs(o[m]).sum()
    return float(num/max(den,1e-30))

ROWS=[]; t0=time.time()
M=prep(); UFULL=M["U"].copy(); M["U"]=M["U"]*0   # UFULL: the per-crystal atomic model + bulk solvent
lab,J=setup(0); tt,fx,wi,bi=bf.rows(lab)
bf.LW=np.array([int(tt[i][-1]) for i in wi]); bf.LB=np.array([int(tt[i][-1]) for i in bi])
root=np.sqrt(M["eps"]*M["Sig"]); sh=M["shell"]; EC=M["ec"]
print("columns ready %.0fs"%(time.time()-t0),flush=True)

for k in range(6):
    f=DD/("k33_d0_%d.pkl"%k)
    if not f.exists(): print("missing",f.name,flush=True); continue
    Zf=pickle.load(open(f,"rb")); F=Zf["F"]; te=Zf["te"]; Est=Zf["E"]; keep={}
    Rr=F.fx[F.isr]; oth=F.fx[~F.isr]; S=oth[:-1]; mo=oth[-1:]
    for n in te:
        Jn=J[n]; W=Jn[:,F.wi]; Bc=Jn[:,F.bi]
        cols=[Jn[:,Rr], Jn[:,S], W@F.V[0][:,:KW].astype(np.float32), Jn[:,mo],
              Bc@F.V[1][:,:KB].astype(np.float32)]
        v=[.1**2]*len(Rr)+F.vs[:-1].tolist()+[1.]*KW+[F.vs[-1]]+[1.]*KB
        X=np.concatenate(cols,1).astype(np.float32); C=np.diag(v)
        assert (np.diag(C)>0).all(), "a zero-variance column would shift the warp block"
        nW0=len(Rr)+len(S); wsl=slice(nW0,nW0+KW)
        base,St=coef(M,F.snap,n,X,C,0,np.zeros(len(Jn),complex))
        stored=Est[n].get("B field %d"%KB)
        ok=(stored is not None) and abs(base-stored)<2e-3
        print(" %s base %.4f stored %s %s %.0fs"%(IDS[n],base,stored,"OK" if ok else "MISMATCH",time.time()-t0),flush=True)

        Zn,sn=M["Zo"][:,n],M["sZ"][:,n]; gs=F.snap.gsc
        Xg=X*gs[:,None].astype(np.float32); ios=Zn/np.maximum(sn,1e-12)
        keep[n]=dict(St=[(c,c0,aa,be,D,vv,x,r,e) for (c,c0,aa,be,D,vv,x,r,e) in St],wsl=(nW0,nW0+KW))
        for hi,(c,c0,aa,be,D,vv,x,r,e) in enumerate(St):
            for t in TG:
                ct=c.copy().astype(float); ct[wsl]*=t
                off=(M["R0"]@c0)*gs + Xg@ct.astype(np.float32)
                ll=float(loglik(M,Zn,sn,x,np.sqrt(np.maximum(vv,1e-12)),D[sh],be[sh],
                                off.real,off.imag,e).mean())
                Ac=np.abs(UFULL[:,n]+EC+off); Ic=Ac**2      # atomic model + solvent + the field
                Ag=np.abs(x+off)                            # series ground state, for reference only
                row=dict(fold=k,crystal=IDS[n],half=hi,t=float(t),ll=ll,
                         n_free=int(len(e)),n_work=int(len(r)),base=base,
                         stored=(float(stored) if stored is not None else None),ok=bool(ok))
                for nm,cut in CUTS:
                    for tag,ix in (("free",e),("work",r)):
                        m=ix[ios[ix]>=cut] if cut else ix
                        row["n_%s_%s"%(tag,nm)]=int(len(m))
                        if len(m)<20: row["R_%s_%s"%(tag,nm)]=None; row["RI_%s_%s"%(tag,nm)]=None; continue
                        Fo_m=np.sqrt(np.maximum(Zn[m],0.))*root[m]
                        row["R_%s_%s"%(tag,nm)]=_R(Fo_m,Ac[m]*root[m],sh[m],NS)
                        row["Rgs_%s_%s"%(tag,nm)]=_R(Fo_m,Ag[m]*root[m],sh[m],NS)
                        row["RI_%s_%s"%(tag,nm)]=_R(Zn[m]*root[m]**2,Ic[m]*root[m]**2,sh[m],NS)
                ROWS.append(row)
        one=[x_["ll"] for x_ in ROWS if x_["crystal"]==IDS[n] and abs(x_["t"]-1)<1e-9]
        print("   t=1 mean %.4f vs base %.4f  delta %.2e"%(np.mean(one),base,np.mean(one)-base),flush=True)
        json.dump(ROWS,open(DD/"sens_nll_vs_r.json","w"))
    pickle.dump(keep,open(DD/("sens_state_%d.pkl"%k),"wb"),protocol=4)
print("DONE %d rows %.0fs"%(len(ROWS),time.time()-t0),flush=True)
