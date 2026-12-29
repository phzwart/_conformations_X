import sys; sys.path.insert(0,".")
from sparse import *
import pickle,time
R=pickle.load(open(LO/"apo_resid.pkl","rb"))
L=lipschitz(); print("step constant L = %.4g"%L,flush=True)
fitm,tst=halves(0)
lams=[.02,.05,.1,.2,.4,.8,1.6]
print("\ncrystal 0: choosing lambda on held-out reflections",flush=True)
r0=R[0].astype(float)
base_=float(np.sum(r0[tst]**2))
best=None
for lam in lams:
    rho=fista(np.where(fitm,r0,0.),lam*np.abs(AT(r0)).max()/np.abs(AT(r0)).max(),L,iters=60) if False else fista(np.where(fitm,r0,0.),lam,L,iters=60)
    pr=A(rho); ss=float(np.sum((r0[tst]-pr[tst])**2)); nz=int((np.abs(rho)>1e-12).sum())
    print("  lam %5.2f   held-out SS %.5f  (no map %.5f, drop %5.2f%%)  nonzero %7d of %d  peak %.4f"%(
        lam,ss,base_,100*(base_-ss)/base_,nz,NG,float(np.abs(rho).max())),flush=True)
    if best is None or ss<best[1]: best=(lam,ss,rho)
print("\nbest lambda %.2f"%best[0],flush=True)
pickle.dump(dict(lam=best[0],L=L,rho0=best[2].astype(np.float32)),open(LO/"sparse0.pkl","wb"),protocol=4)
