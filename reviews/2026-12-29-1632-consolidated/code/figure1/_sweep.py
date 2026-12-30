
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
soft=V[:,keep[np.argsort(ev[keep])]]; SOFT=soft[:,0]/np.linalg.norm(soft[:,0])
rms_of=lambda v: float(np.sqrt((v.reshape(4,2)**2).sum(1).mean()))
cs=lambda a,b: float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
q_c=iso95(NSET,5); q_d=iso95(NSET,len(H))
def seq(v,q):
    n=0
    for i in range(len(q)):
        if i<len(v) and v[i]>q[i]: n+=1
        else: break
    return n

def one(amp_A,seed):
    rng=np.random.default_rng(seed)
    Xr=X0+rng.normal(0,REF_OFF,(4,2))
    I0=Iof(X0); sig=NOISE*I0.mean()
    a=rng.normal(0,amp_A/rms_of(SOFT),NSET)
    Iobs=np.array([Iof(X0+(a[i]*SOFT).reshape(4,2))+rng.normal(0,sig,len(H)) for i in range(NSET)])
    M=np.array([refine(Iobs[i],sig,Xr,1.0) for i in range(NSET)])
    C=(M.reshape(NSET,8)-X0.ravel())@Pr.T
    vc,Cc=shares(C); _,_,vt1=np.linalg.svd(Cc,full_matrices=False)
    Yd=(Iobs-Iof(Xr))/sig; vd,Yc=shares(Yd); _,_,vt2=np.linalg.svd(Yc,full_matrices=False)
    J,_=derivs(CELL); gd=(J/sig).T@vt2[0]
    return (seq(vc,q_c),vc[0],cs(vt1[0],SOFT),rms_of(C.std(0)*0+C.reshape(NSET,4,2).std(0).ravel()),
            seq(vd,q_d),vd[0],cs(gd,SOFT))

AMPS=[0.0,0.002,0.004,0.008,0.015,0.030,0.060]; R=10
print("planted along the softest restraint mode; model spread where nothing is planted: see row 0")
print("%8s | %-28s | %-22s"%("planted","coordinates","difference maps"))
print("%8s | %5s %7s %7s %8s | %5s %8s %7s"%("rms (A)","called","share","cos","spread","called","share","cos"))
rows={}
for A in AMPS:
    o=np.array([one(A,900+37*k+int(A*1000)) for k in range(R)])
    rows[A]=o
    print("%8.3f | %5.1f %7.3f %7.3f %8.4f | %5.1f %8.4f %7.3f"%(
        A,np.median(o[:,0]),np.median(o[:,1]),np.median(o[:,2]),np.median(o[:,3]),
        np.median(o[:,4]),np.median(o[:,5]),np.median(o[:,6])))
import pickle; pickle.dump({str(k):v for k,v in rows.items()},open("sweep_soft.pkl","wb"))
n0=rows[0.0]
print("\nnothing planted: coordinates call %s"%np.bincount(n0[:,0].astype(int),minlength=4).tolist())
for A in AMPS[1:]:
    o=rows[A]
    print("%.3f A: coordinates call %s, maps call %s"%(A,np.bincount(o[:,0].astype(int),minlength=4).tolist(),
        np.bincount(o[:,4].astype(int),minlength=3).tolist()))
