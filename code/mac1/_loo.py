"""True leave-one-crystal-out: refit the series without each crystal, then score that crystal.

The paper's held-out-crystal numbers drop a whole fold, five or six crystals at a time. This drops one,
so the basis a crystal is judged by is estimated from the other 33. One file per crystal, written as
soon as that crystal is done and skipped on a later pass, so the run resumes where it stopped.

Each file keeps the layer scores and the fitted common value, the latter for a delete-one-crystal
jackknife later, which the fold fits cannot support."""
import os; os.environ.setdefault("KW","3"); os.environ.setdefault("KB","3")
import numpy as np, pickle, json, time
import bf
from bf import *

OUTD=DD/"loo"; OUTD.mkdir(exist_ok=True)
t0=time.time()
M=prep(); M["U"]=M["U"]*0
lab,J=setup(0); t_,fx,wi,bi=bf.rows(lab)
bf.LW=np.array([int(t_[i][-1]) for i in wi]); bf.LB=np.array([int(t_[i][-1]) for i in bi])
print("columns ready %.0fs | %d crystals, KW=%d KB=%d"%(time.time()-t0,N,KW,KB),flush=True)

done=0
for n in range(N):
    f=OUTD/("loo_%02d.pkl"%n)
    if f.exists(): done+=1; print("have %s"%IDS[n],flush=True); continue
    tr=[i for i in range(N) if i!=n]
    F=bf.fit4(M,J,lab,tr)
    E=bf.layers4(M,F,n,J[n])
    pickle.dump(dict(E=E,z=np.asarray(F.z),n=int(n),id=IDS[n],tr=tr),open(f,"wb"),protocol=4)
    done+=1
    print("%-12s %4.0fs  done %d/%d  %s"%(IDS[n],time.time()-t0,done,N,
          {a:round(v,4) for a,v in E.items() if a in ("scale and B","warp 3","B field 3","density 3")}),flush=True)
print("DONE %d of %d in %.0fs"%(done,N,time.time()-t0),flush=True)
