
import sys; sys.path.insert(0,".")
import numpy as np
from ureago import X0, CELL, H, B0, NOISE, derivs
from ureares import Iof, rigid_basis, shares, iso95, NSET, REF_OFF
from scipy.optimize import least_squares
PAIRS=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
Rg=rigid_basis(X0); Pr=np.eye(8)-Rg@Rg.T
cs=lambda a,b: float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
def jac(X,pairs,sig):
    J=np.zeros((len(pairs),8))
    for r,(i,j) in enumerate(pairs):
        d=X[i]-X[j]; u=d/np.linalg.norm(d)
        J[r,2*i:2*i+2]=u/sig[r]; J[r,2*j:2*j+2]=-u/sig[r]
    return J
# --- modes by the mirror through C=O, inside the bond-preserving null space ---
JB=jac(X0,PAIRS[:3],np.array([0.02]*3)); ev,V=np.linalg.eigh(Pr@(JB.T@JB)@Pr)
keep=np.argsort(ev)[3:]; o=np.argsort(ev[keep]); NS=V[:,keep[o]][:,:2]
ax=(X0[1]-X0[0]); ax=ax/np.linalg.norm(ax); Rf=2*np.outer(ax,ax)-np.eye(2)
Mm=np.zeros((8,8)); perm={0:0,1:1,2:3,3:2}
for i,j in perm.items(): Mm[2*j:2*j+2,2*i:2*i+2]=Rf
Q=np.linalg.qr(NS)[0]; Msub=Q.T@Mm@Q
w,U=np.linalg.eigh((Msub+Msub.T)/2)
ANTI=Q@U[:,np.argmin(w)]; SYN=Q@U[:,np.argmax(w)]
ANTI/=np.linalg.norm(ANTI); SYN/=np.linalg.norm(SYN)
print("mirror eigenvalues on the null space: %s  (-1 = anti, +1 = syn)"%np.round(w,3).tolist())
pm=lambda v: jac(X0,PAIRS,np.ones(6))@v
print("anti changes: "+" ".join("%s %+.3f"%(n,x) for n,x in zip(["C-O","C-N1","C-N2","O..N1","O..N2","N1..N2"],pm(ANTI))))
print("syn  changes: "+" ".join("%s %+.3f"%(n,x) for n,x in zip(["C-O","C-N1","C-N2","O..N1","O..N2","N1..N2"],pm(SYN))))
rms_of=lambda v: float(np.sqrt((v.reshape(4,2)**2).sum(1).mean()))
IDEAL=np.array([np.linalg.norm(X0[i]-X0[j]) for i,j in PAIRS])
def make(kind):
    if kind=="none": return None,None
    if kind=="bonds":  return PAIRS[:3],np.array([0.02]*3)
    if kind=="full":   return PAIRS,np.array([0.02]*3+[0.04]*3)
    if kind=="tight":  return PAIRS,np.array([0.002]*3+[0.004]*3)
    if kind=="loose":  return PAIRS,np.array([0.2]*3+[0.4]*3)
def refiner(pairs,sig,Iobs,s,Xr):
    def res(v):
        X=v.reshape(4,2); r=[(Iobs-Iof(X))/s]
        if pairs is not None:
            dd=np.array([np.linalg.norm(X[i]-X[j]) for i,j in pairs])
            ideal=np.array([IDEAL[PAIRS.index(p)] for p in pairs])
            r.append((dd-ideal)/sig)
        return np.concatenate(r)
    return least_squares(res,Xr.ravel(),method="lm",max_nfev=8000).x.reshape(4,2)
q_c=iso95(NSET,5)
def seq(v,q):
    n=0
    for i in range(len(q)):
        if i<len(v) and v[i]>q[i]: n+=1
        else: break
    return n
print("\n%-7s | %-16s | %s"%("set","coordinates","leading direction"))
print("%-7s | %5s %7s %8s | %7s %7s"%("","called","share","spread","cos anti","cos syn"))
for kind in ("none","bonds","full","tight","loose"):
    pairs,sig=make(kind); out=[]
    for k in range(8):
        rng=np.random.default_rng(500+41*k)
        Xr=X0+rng.normal(0,REF_OFF,(4,2)); I0=Iof(X0); s=NOISE*I0.mean()
        Iobs=np.array([Iof(X0)+rng.normal(0,s,len(H)) for _ in range(NSET)])
        M=np.array([refiner(pairs,sig,Iobs[i],s,Xr) for i in range(NSET)])
        C=(M.reshape(NSET,8)-X0.ravel())@Pr.T
        vc,Cc=shares(C); _,_,vt=np.linalg.svd(Cc,full_matrices=False)
        out.append((seq(vc,q_c),vc[0],rms_of(C.reshape(NSET,4,2).std(0).ravel()),cs(vt[0],ANTI),cs(vt[0],SYN)))
    a=np.array(out)
    print("%-7s | %5.1f %7.3f %8.4f | %7.3f %7.3f"%(kind,np.median(a[:,0]),np.median(a[:,1]),
          np.median(a[:,2]),np.median(a[:,3]),np.median(a[:,4])))
