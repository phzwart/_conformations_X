"""Anisotropy of the ensemble-derived positional prior.

C_i = sum_k var_n(a_nk) v_k(x_i) v_k(x_i)^T, with v_k the displacement field k puts on atom i and
a_nk crystal n's loading on it.  If the eigenvalues of C_i are comparable the prior restrains nothing;
the ratio across atoms is what decides whether a directional restraint has any purchase."""
import sys,os; sys.path.insert(0,".")
import iw; from iw import *
import lr; from lr import *
import pickle,numpy as np
f=DD/"k4_d0_all.pkl"
print("fit:",f,"exists",f.exists(),flush=True)
z=pickle.load(open(f,"rb")); F=z["F"]; lab=z["lab"]
print("fit attributes:",[a for a in dir(F) if not a.startswith("_")][:24],flush=True)
B,_=fields(0)
print("basis",B.shape,"V",F.V.shape,"levels",np.unique(F.lev),"s2",np.asarray(F.s2).round(7).tolist(),flush=True)
al=np.asarray(F.al); print("crystal loadings",al.shape,"sd per field",al.std(0).round(5).tolist(),flush=True)
W=B[:,F.wi]                                   # warp columns of the basis
NAt=W.shape[0]//3
vk=[(W@F.V[:,k]).reshape(NAt,3) for k in range(F.V.shape[1])]
w=al.std(0)**2
C=np.zeros((NAt,3,3))
for k,v in enumerate(vk): C+=w[k]*np.einsum("ia,ib->iab",v,v)
ev=np.linalg.eigvalsh(C)                      # ascending
keep=ev[:,2]>0
r=np.full(NAt,np.nan); r[keep]=ev[keep,2]/np.maximum(ev[keep,0],1e-30)
r2=np.full(NAt,np.nan); r2[keep]=ev[keep,2]/np.maximum(ev[keep,1],1e-30)
rms=np.sqrt(ev.sum(1))
print("\natoms %d, fields %d"%(NAt,len(vk)),flush=True)
print("rms displacement the prior allows: median %.4f A, 5th %.4f, 95th %.4f"%(
    np.median(rms),np.percentile(rms,5),np.percentile(rms,95)),flush=True)
print("\neigenvalue ratio, largest over smallest:")
for q in (5,25,50,75,95): print("   %2dth percentile  %12.3g"%(q,np.nanpercentile(r,q)),flush=True)
print("eigenvalue ratio, largest over middle:")
for q in (5,25,50,75,95): print("   %2dth percentile  %12.3g"%(q,np.nanpercentile(r2,q)),flush=True)
print("\nrank of the per-atom covariance (fields span 3D at an atom when this is 3):")
tol=1e-12*ev[:,2:3]; print("   rank 1: %d atoms, rank 2: %d, rank 3: %d"%(
    int(((ev>tol).sum(1)==1).sum()),int(((ev>tol).sum(1)==2).sum()),int(((ev>tol).sum(1)==3).sum())),flush=True)
pickle.dump(dict(C=C.astype(np.float32),ev=ev,rms=rms),open(HERE/"lowocc"/"aniso.pkl","wb"),protocol=4)
