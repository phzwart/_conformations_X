
import sys; sys.path.insert(0,".")
import numpy as np, pickle
from ureago import X0, CELL, H, NOISE, derivs
from ureares import Iof, rigid_basis, shares, iso95, NSET, REF_OFF
from scipy.optimize import least_squares
BONDS=[(0,1),(0,2),(0,3)]; ANG=[(1,0,2),(1,0,3),(2,0,3)]
SB, SA = 0.02, 2.0                     # library-standard: 0.02 A bonds, 2 deg angles
Rg=rigid_basis(X0); Pr=np.eye(8)-Rg@Rg.T
cs=lambda a,b: float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
rms_of=lambda v: float(np.sqrt((v.reshape(4,2)**2).sum(1).mean()))
def bl(X): return np.array([np.linalg.norm(X[i]-X[j]) for i,j in BONDS])
def ang(X):
    out=[]
    for i,c,j in ANG:
        u=X[i]-X[c]; v=X[j]-X[c]
        out.append(np.degrees(np.arccos(np.clip(u@v/(np.linalg.norm(u)*np.linalg.norm(v)),-1,1))))
    return np.array(out)
B_ID, A_ID = bl(X0), ang(X0)
def num_jac(f,eps=1e-6):
    base=f(X0); J=np.zeros((len(base),8))
    for c in range(8):
        d=np.zeros(8); d[c]=eps
        J[:,c]=(f((X0.ravel()+d).reshape(4,2))-f((X0.ravel()-d).reshape(4,2)))/(2*eps)
    return J
JB_, JA_ = num_jac(bl), num_jac(ang)
HR=(JB_/SB).T@(JB_/SB)+(JA_/SA).T@(JA_/SA)
ev,V=np.linalg.eigh(Pr@HR@Pr); keep=np.argsort(ev)[3:]; o=np.argsort(ev[keep])
lam=ev[keep][o]; W=V[:,keep[o]]; SOFT=W[:,0]
print("restraint internal eigenvalues at library sigmas: %s"%" ".join("%.3g"%x for x in lam))
print("softest mode changes bonds %s A, angles %s deg"%(
    np.round(JB_@SOFT,3).tolist(),np.round(JA_@SOFT,2).tolist()))
JI,_=derivs(CELL); I0=Iof(X0)
print("intensity Jacobian %s"%(JI.shape,))
def refine(Iobs,s,Xr):
    def res(v):
        X=v.reshape(4,2)
        return np.concatenate([(Iobs-Iof(X))/s,(bl(X)-B_ID)/SB,(ang(X)-A_ID)/SA])
    return least_squares(res,Xr.ravel(),method="lm",max_nfev=8000).x.reshape(4,2)
q_c=iso95(NSET,5); q_d=iso95(NSET,len(H))
def seq(v,q):
    n=0
    for i in range(len(q)):
        if i<len(v) and v[i]>q[i]: n+=1
        else: break
    return n
Q2=np.linalg.qr(W[:,:2])[0]
rows=[]
print("\n%6s | %8s | %-30s | %-16s"%("noise","alpha/wl","coordinates","maps"))
print("%6s | %8s | %6s %7s %7s %8s | %6s %8s"%("","ratio","called","share","cos soft","spread","called","share"))
for nz in (0.01,0.04,0.15,0.4,1.0,2.5,6.0):
    s=nz*I0.mean(); A=(JI/s).T@(JI/s)
    alpha=float(SOFT@A@SOFT); wl=float(SOFT@HR@SOFT); ratio=alpha/wl
    out=[]
    for k in range(16):
        rng=np.random.default_rng(700+41*k)
        Xr=X0+rng.normal(0,REF_OFF,(4,2))
        Iobs=np.array([I0+rng.normal(0,s,len(H)) for _ in range(NSET)])
        M=np.array([refine(Iobs[i],s,Xr) for i in range(NSET)])
        C=(M.reshape(NSET,8)-X0.ravel())@Pr.T
        vc,Cc=shares(C)
        if not np.isfinite(Cc).all(): continue
        _,_,vt1=np.linalg.svd(Cc,full_matrices=False)
        Yd=(Iobs-Iof(Xr))/s; vd,Yc=shares(Yd); _,_,vt2=np.linalg.svd(Yc,full_matrices=False)
        sub=np.linalg.qr(vt1[:2].T)[0]
        out.append((seq(vc,q_c),vc[0],cs(vt1[0],SOFT),rms_of(C.reshape(NSET,4,2).std(0).ravel()),
                    seq(vd,q_d),vd[0],float(np.linalg.svd(sub.T@Q2,compute_uv=False)[0])))
    a=np.array(out); m=np.median(a,axis=0)
    rows.append(dict(noise=nz,ratio=ratio,nc=m[0],vc1=m[1],cos=m[2],spread=m[3],nd=m[4],vd1=m[5],pc1=m[6],
                     nc_all=np.bincount(a[:,0].astype(int),minlength=5).tolist(),
                     nd_all=np.bincount(a[:,4].astype(int),minlength=3).tolist()))
    print("%6.2f | %8.2f | %6.1f %7.3f %7.3f %8.4f | %6.1f %8.4f"%(nz,ratio,m[0],m[1],m[2],m[3],m[4],m[5]))
pickle.dump(dict(rows=rows,lam=lam,SOFT=SOFT),open("induction.pkl","wb"))
print("\ncoordinate components called, by noise: %s"%[(r["noise"],r["nc_all"]) for r in rows])
print("map components called, by noise: %s"%[(r["noise"],r["nd_all"]) for r in rows])
print("saved induction.pkl")
