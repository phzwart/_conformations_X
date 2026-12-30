
import sys; sys.path.insert(0,".")
import numpy as np, pickle
from urea import svec, sf_at, cell_matrix
from ureago import X0, CELL, H, derivs, B0, Ical
from ureares import Iof, rigid_basis, shares, iso95, NSET, REF_OFF
from scipy.optimize import least_squares
DCUT=2.2
S=svec(H); dsp=1.0/np.linalg.norm(S,axis=1); MASK=dsp>=DCUT
SS=(np.linalg.norm(S[MASK],axis=1)**2)        # s^2 for the B term
nref=int(MASK.sum())
BONDS=[(0,1),(0,2),(0,3)]; ANG=[(1,0,2),(1,0,3),(2,0,3)]; SB,SA=0.02,2.0
Rg=rigid_basis(X0); Pr=np.eye(8)-Rg@Rg.T; U=np.linalg.svd(Pr)[0][:,:5]
cs=lambda a,b: float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
rms_of=lambda v: float(np.sqrt((v.reshape(4,2)**2).sum(1).mean()))
def bl(X): return np.array([np.linalg.norm(X[i]-X[j]) for i,j in BONDS])
def ang(X):
    o=[]
    for i,c,j in ANG:
        u=X[i]-X[c]; v=X[j]-X[c]
        o.append(np.degrees(np.arccos(np.clip(u@v/(np.linalg.norm(u)*np.linalg.norm(v)),-1,1))))
    return np.array(o)
B_ID,A_ID=bl(X0),ang(X0)
def num_jac(f,eps=1e-6):
    b=f(X0); J=np.zeros((len(b),8))
    for c in range(8):
        d=np.zeros(8); d[c]=eps
        J[:,c]=(f((X0.ravel()+d).reshape(4,2))-f((X0.ravel()-d).reshape(4,2)))/(2*eps)
    return J
JB_,JA_=num_jac(bl),num_jac(ang)
HR=(JB_/SB).T@(JB_/SB)+(JA_/SA).T@(JA_/SA)
ev,V=np.linalg.eigh(Pr@HR@Pr); keep=np.argsort(ev)[3:]; o=np.argsort(ev[keep])
lam=ev[keep][o]; W=V[:,keep[o]]; SOFT=W[:,0]
BREATHE=W[:,2]
I0=Iof(X0); s=I0[MASK].mean()/3.0
print("%d reflections, mean I/sigma %.2f, restraint eigenvalues %s"%(nref,I0[MASK].mean()/s," ".join("%.3g"%x for x in lam)))
CONV=[]
def model(v):
    X=v[:8].reshape(4,2); k=v[8]; dB=v[9]
    return k*Iof(X)[MASK]*np.exp(-2*dB*SS)
def refine(Iobs,Xr,restrain=True):
    def res(v):
        r=[(Iobs-model(v))/s]
        X=v[:8].reshape(4,2)
        if restrain: r += [(bl(X)-B_ID)/SB,(ang(X)-A_ID)/SA]
        return np.concatenate(r)
    out=least_squares(res,np.concatenate([Xr.ravel(),[1.0,0.0]]),method="lm",max_nfev=20000)
    CONV.append(int(out.status>0)); return out.x
q_c=iso95(NSET,5); q_d=iso95(NSET,nref)
def seq(v,q):
    n=0
    for i in range(len(q)):
        if i<len(v) and v[i]>q[i]: n+=1
        else: break
    return n
print("\n%-14s | %6s %7s %8s %9s %8s | %6s %8s"%("arm","called","share","cos soft","cos breath","spread","maps","share"))
for tag,restrain in (("restrained",True),("no restraints",False)):
    out=[]
    for k in range(16):
        rng=np.random.default_rng(900+41*k)
        Xr=X0+rng.normal(0,REF_OFF,(4,2))
        Iobs=np.array([I0[MASK]+rng.normal(0,s,nref) for _ in range(NSET)])
        P=np.array([refine(Iobs[i],Xr,restrain) for i in range(NSET)])
        C=(P[:,:8]-X0.ravel())@Pr.T
        if not np.isfinite(C).all(): continue
        vc,Cc=shares(C); _,_,vt1=np.linalg.svd(Cc,full_matrices=False)
        Yd=(Iobs-Iof(Xr)[MASK])/s; vd,_=shares(Yd)
        proj=C@SOFT
        out.append((seq(vc,q_c),vc[0],cs(vt1[0],SOFT),cs(vt1[0],BREATHE),
                    rms_of(C.reshape(NSET,4,2).std(0).ravel()),seq(vd,q_d),vd[0],
                    float(np.std(proj)),float(np.std(P[:,8])),float(np.std(P[:,9]))))
    a=np.array(out); m=np.median(a,axis=0)
    print("%-14s | %6.1f %7.3f %8.3f %9.3f %8.4f | %6.1f %8.4f"%(tag,m[0],m[1],m[2],m[3],m[4],m[5],m[6]))
    print("%-14s   called %s  fits converged %d of %d"%("",np.bincount(a[:,0].astype(int),minlength=6).tolist(),sum(CONV),len(CONV)))
    print("%-14s   spread along soft mode %.4f A; scale sd %.4f; dB sd %.3f"%("",m[7],m[8],m[9]))
    CONV.clear()
print("\ndone")
