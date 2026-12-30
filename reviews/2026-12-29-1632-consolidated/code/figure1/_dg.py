
import sys; sys.path.insert(0,".")
import numpy as np, rot
from rot import *
D=build_rot(0,0.06,plant=True)
fw=toy.Forward(DMIN,B0,L=6.0); I0=fw.I(toy.x0)
print("model intensity across the 30 reflections:")
print("  min %.3e  median %.3e  max %.3e  ratio max/min %.1e"%(I0.min(),np.median(I0),I0.max(),I0.max()/I0.min()))
print("  smallest five:",np.sort(I0)[:5].round(4).tolist())
print("observed mean intensity: min %.3e  median %.3e  max %.3e"%(D["I"].mean(0).min(),np.median(D["I"].mean(0)),D["I"].mean(0).max()))
print("sigma: %.3e to %.3e ; worst I/sig %.2f"%(D["sig"].min(),D["sig"].max(),(D["I"].mean(0)/D["sig"]).min()))
Y=residual(D,False)
p=(Y**2).sum(0); p=p/p.sum()
o=np.argsort(-p)
print("\nlog-residual power by reflection: top five share %.3f, top one %.3f"%(p[o[:5]].sum(),p[o[0]]))
print("  those reflections' model intensity:",I0[o[:5]].round(4).tolist())
print("  their I/sig:",(D["I"].mean(0)/D["sig"])[o[:5]].round(2).tolist())
u,s,vt=np.linalg.svd(Y,full_matrices=False)
q=vt[0]**2
print("leading component concentration: top one reflection %.3f, top three %.3f"%(np.sort(q)[-1],np.sort(q)[-3:].sum()))
print("\n-> the log transform blows up where the model intensity is near a node of the transform")
PY2=1
