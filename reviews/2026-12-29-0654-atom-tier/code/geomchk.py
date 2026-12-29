import sys; sys.path.insert(0,".")
from geom import *
from phridge.worker.geometry.curvature import RestraintCurvature, curvature_summary
import numpy as np, torch
T,info=tables(); print("bonds %d, angles %d"%(info["nbond"],info["nangle"]),flush=True)
cur=RestraintCurvature(T)
x0=torch.as_tensor(X0_,dtype=torch.float64)
print("energy at the starting geometry: %.6g  (should be ~0)"%float(cur.energy_from_residuals(x0)),flush=True)
rg=np.random.default_rng(0)
for sh in (0.02,0.05,0.10,0.25):
    xs=x0+torch.as_tensor(rg.normal(0,sh,X0_.shape),dtype=torch.float64)
    print("  shaken by %.2f A rms -> energy %.4g"%(sh,float(cur.energy_from_residuals(xs))),flush=True)
d=cur.gn_diagonal(x0); print("\ncurvature summary at the starting geometry:",curvature_summary(d),flush=True)
