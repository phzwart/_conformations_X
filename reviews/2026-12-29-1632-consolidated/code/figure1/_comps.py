
import sys; sys.path.insert(0,".")
import numpy as np, pickle
from urea import svec
from ureago import X0, CELL, H, derivs
from ureares import Iof, rigid_basis, shares, iso95, REF_OFF
from scipy.optimize import least_squares
DCUT=2.2; NSET=1000
S=svec(H); dsp=1.0/np.linalg.norm(S,axis=1); MASK=dsp>=DCUT
SS=np.linalg.norm(S[MASK],axis=1)**2; nref=int(MASK.sum())
BONDS=[(0,1),(0,2),(0,3)]; ANG=[(1,0,2),(1,0,3),(2,0,3)]; SB,SA=0.02,2.0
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
JB,JA=num_jac(bl),num_jac(ang)
Rg=rigid_basis(X0); Pr=np.eye(8)-Rg@Rg.T
HR=(JB/SB).T@(JB/SB)+(JA/SA).T@(JA/SA)
ev,V=np.linalg.eigh(Pr@HR@Pr); keep=np.argsort(ev)[3:]; o=np.argsort(ev[keep])
lam=ev[keep][o]; W=V[:,keep[o]]
MN=["scissor","rock","sym stretch","mixed sym","rock+antisym"]
V0=pickle.load(open("blend_design.pkl","rb"))["V0"]
rms_of=lambda v: float(np.sqrt((v.reshape(4,2)**2).sum(1).mean()))
cs=lambda a,b: float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
I0=Iof(X0); s=I0[MASK].mean()/3.0
def model(v):
    X=v[:8].reshape(4,2); return v[8]*Iof(X)[MASK]*np.exp(-2*v[9]*SS)
def refine(Iobs,Xr):
    def res(v):
        X=v[:8].reshape(4,2)
        return np.concatenate([(Iobs-model(v))/s,(bl(X)-B_ID)/SB,(ang(X)-A_ID)/SA])
    return least_squares(res,np.concatenate([Xr.ravel(),[1.0,0.0]]),method="lm",max_nfev=20000).x
q_c=iso95(NSET,5)
print("restraint modes: %s"%", ".join("%d %s (%.0f)"%(i+1,MN[i],lam[i]) for i in range(5)))
print("\n%-12s %-5s %7s | %s"%("arm","comp","share","cosine to each restraint mode, then to the planted direction"))
for tag,AMP in (("nothing",0.0),("0.10 planted",0.10)):
    rng=np.random.default_rng(2000)
    Xr=X0+rng.normal(0,REF_OFF,(4,2))
    a=rng.normal(0,AMP/rms_of(V0),NSET) if AMP>0 else np.zeros(NSET)
    Iobs=np.array([Iof(X0+(a[i]*V0).reshape(4,2))[MASK]+rng.normal(0,s,nref) for i in range(NSET)])
    P=np.array([refine(Iobs[i],Xr) for i in range(NSET)])
    C=(P[:,:8]-X0.ravel())@Pr.T
    vc,Cc=shares(C); u,sv,vt=np.linalg.svd(Cc,full_matrices=False)
    n=0
    for i in range(len(q_c)):
        if i<len(vc) and vc[i]>q_c[i]: n+=1
        else: break
    for k in range(3):
        amp=sv[k]/np.sqrt(len(Cc))
        print("%-12s %-5d %7.3f | %s | planted %.2f | rms %.4f A%s"%(
            tag if k==0 else "",k+1,vc[k],
            "  ".join("%s %.2f"%(MN[i],cs(vt[k],W[:,i])) for i in range(5)),
            cs(vt[k],V0),amp," called" if k<n else ""))
    print("%-12s thresholds %s ; called %d"%("",np.round(q_c[:3],3).tolist(),n))
