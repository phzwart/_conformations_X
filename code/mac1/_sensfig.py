"""Curves and crossover from the sensitivity run."""
import json, numpy as np, os
from collections import defaultdict
D=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"d2.5","bf","sens_nll_vs_r.json")))
U1=0.00751                      # rms displacement of the fitted field, Angstrom
TG=sorted({r["t"] for r in D}); cr=sorted({r["crystal"] for r in D})
print("rows %d  crystals %d  t values %s"%(len(D),len(cr),TG))

def col(key):
    """mean over the two halves per crystal, then over crystals, at each t"""
    out=[]
    for t in TG:
        per=defaultdict(list)
        for r in D:
            if abs(r["t"]-t)<1e-9 and r.get(key) is not None: per[r["crystal"]].append(r[key])
        v=[np.mean(x) for x in per.values()]
        out.append((np.mean(v), np.std(v)/np.sqrt(max(len(v),1)), len(v)))
    return np.array([o[0] for o in out]), np.array([o[1] for o in out]), [o[2] for o in out]

ll,lle,nll_n = col("ll")
rf,rfe,_     = col("R_free_all")
rw,rwe,_     = col("R_work_all")
rfi,_,_      = col("RI_free_all")
rgs,_,_      = col("Rgs_free_all")
i0=TG.index(0.0); i1=TG.index(1.0)
g  = ll-ll[i0]; dRf = rf-rf[i0]; dRw = rw-rw[i0]; dRI = rfi-rfi[i0]

nfree=np.mean([r["n_free"] for r in D])
seR = rf[i0]/np.sqrt(2*nfree)                       # reproducibility of R-free on this partition
print("\n  t      u (A)     dNLL/obs     dNLL total     R-free      dR-free     dR-work     dR_I-free")
for j,t in enumerate(TG):
    print("  %-5.2f  %.5f   %+10.5f   %+11.1f   %.5f   %+9.6f   %+9.6f   %+9.6f"
          %(t, t*U1, g[j], g[j]*nfree, rf[j], dRf[j], dRw[j], dRI[j]))
print("\nR-free at t=0 %.4f | its standard error on %d reflections %.5f"%(rf[i0],nfree,seR))
print("R-free against the series ground state at t=0, for reference: %.4f"%rgs[i0])

# fit dNLL = G t(2-t) and dR = a t + b t^2
t=np.array(TG); A=np.c_[t*(2-t)]; G=float(np.linalg.lstsq(A,g,rcond=None)[0][0])
Ar=np.c_[t,t**2]; a,b=np.linalg.lstsq(Ar,dRf,rcond=None)[0]
print("\nfitted  dNLL = G t(2-t),  G = %+.5f per observation   (measured at t=1: %+.5f)"%(G,g[i1]))
print("fitted  dR-free = a t + b t^2,  a = %+.3e  b = %+.3e   (measured at t=1: %+.6f)"%(a,b,dRf[i1]))
print("\nat the fitted amplitude u = %.5f A:"%U1)
print("  likelihood  %+.5f per observation = %+.1f log units over %d held-out reflections"%(g[i1],g[i1]*nfree,nfree))
print("  R-free      %+.6f  =  %.2f of its own standard error"%(dRf[i1],abs(dRf[i1])/seR))
u_needed = U1*abs(seR/a) if a else float("nan")
print("\namplitude at which R-free would move by one standard error: u = %.4f A  (%.0fx the fitted field)"%(u_needed,u_needed/U1))
json.dump(dict(t=TG,u=[x*U1 for x in TG],dnll=g.tolist(),rfree=rf.tolist(),drfree=dRf.tolist(),
               drwork=dRw.tolist(),drI=dRI.tolist(),G=G,a=float(a),b=float(b),seR=float(seR),
               nfree=float(nfree),u1=U1,rgs0=float(rgs[i0])),
          open("sens_summary.json","w"),indent=1)
print("\nwrote sens_summary.json")
