
import sys; sys.path.insert(0,".")
import numpy as np
from ureares import *
from ureago import ZEL, derivs

PAIRS_=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]; SIGD_=np.array([0.02]*3+[0.04]*3)
def jac(X):
    J=np.zeros((6,8))
    for r,(i,j) in enumerate(PAIRS_):
        d=X[i]-X[j]; n=np.linalg.norm(d); u=d/n
        J[r,2*i:2*i+2]=u/SIGD_[r]; J[r,2*j:2*j+2]=-u/SIGD_[r]
    return J
HR=jac(X0).T@jac(X0); Rg=rigid_basis(X0); Pr=np.eye(8)-Rg@Rg.T
ev,V=np.linalg.eigh(Pr@HR@Pr); keep=np.argsort(ev)[3:]
order=np.argsort(ev[keep]); soft=V[:,keep[order]]; lam=ev[keep][order]
SOFT=soft[:,0]/np.linalg.norm(soft[:,0]); Q2=np.linalg.qr(soft[:,:2])[0]
rms_of=lambda v: float(np.sqrt((v.reshape(4,2)**2).sum(1).mean()))
cs=lambda a,b: float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
q_c=iso95(NSET,5); q_d=iso95(NSET,len(H))
def seq(v,q):
    n=0
    for i in range(len(q)):
        if i<len(v) and v[i]>q[i]: n+=1
        else: break
    return n
print("restraint eigenvalues (soft first):",np.round(lam,1).tolist())
print("separation of the two soft from the rest: factor %.1f"%(lam[2]/lam[1]))
AMP=0.008
def one(amp,seed,keep_arrays=False):
    rng=np.random.default_rng(seed)
    Xr=X0+rng.normal(0,REF_OFF,(4,2))
    I0=Iof(X0); sig=NOISE*I0.mean()
    a=rng.normal(0,amp/rms_of(SOFT),NSET) if amp>0 else np.zeros(NSET)
    Iobs=np.array([Iof(X0+(a[i]*SOFT).reshape(4,2))+rng.normal(0,sig,len(H)) for i in range(NSET)])
    M=np.array([refine(Iobs[i],sig,Xr,1.0) for i in range(NSET)])
    C=(M.reshape(NSET,8)-X0.ravel())@Pr.T
    vc,Cc=shares(C); _,_,vt1=np.linalg.svd(Cc,full_matrices=False)
    Yd=(Iobs-Iof(Xr))/sig; vd,Yc=shares(Yd); _,_,vt2=np.linalg.svd(Yc,full_matrices=False)
    J,_=derivs(CELL); gd=(J/sig).T@vt2[0]
    nc=seq(vc,q_c)
    sub=np.linalg.qr(vt1[:max(nc,2)].T)[0]
    pc=np.linalg.svd(sub[:,:2].T@Q2,compute_uv=False)
    out=dict(nc=nc,vc1=vc[0],pc=pc,cos_c=cs(vt1[0],SOFT),
             nd=seq(vd,q_d),vd1=vd[0],cos_d=cs(gd,SOFT),
             spread=rms_of(C.reshape(NSET,4,2).std(0).ravel()))
    if keep_arrays:
        g,mp=synth(vt2[0],Xr); out["C"]=C; out["map"]=mp; out["grid"]=g
    return out
res={}
for tag,amp in (("empty",0.0),("planted",AMP)):
    R=[one(amp,500+41*k,keep_arrays=(k==0)) for k in range(20)]
    med=lambda k: float(np.median([r[k] for r in R]))
    cnt=lambda k,m: np.bincount([r[k] for r in R],minlength=m).tolist()
    pc=np.median(np.array([r["pc"] for r in R]),axis=0)
    res[tag]=dict(R=R,med_vc1=med("vc1"),med_vd1=med("vd1"),nc=cnt("nc",4),nd=cnt("nd",4),
                  cos_c=med("cos_c"),cos_d=med("cos_d"),spread=med("spread"),pc=pc)
    print("\n%s (planted %.3f A rms along the softest restraint mode)"%(tag,amp))
    print("  coordinates: called %s  share %.3f  cos to soft mode %.3f  subspace %s  spread %.4f A"%(
        cnt("nc",4),med("vc1"),med("cos_c"),np.round(pc,3).tolist(),med("spread")))
    print("  maps       : called %s  share %.4f  cos to soft mode %.3f"%(cnt("nd",4),med("vd1"),med("cos_d")))
z={}
for tag in ("empty","planted"):
    r=res[tag]["R"][0]
    z[tag+"_C"]=r["C"]; z[tag+"_map"]=r["map"]
z["grid"]=res["empty"]["R"][0]["grid"]; z["SOFT"]=SOFT; z["AMP"]=AMP
np.savez("fig1_final.npz",**z)
import pickle; pickle.dump({k:{kk:vv for kk,vv in v.items() if kk!="R"} for k,v in res.items()},open("fig1_final_stats.pkl","wb"))
print("\nsaved fig1_final.npz")
