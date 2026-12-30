
import sys; sys.path.insert(0,".")
import numpy as np
from urea import svec
from ureago import X0, CELL, H, derivs
from ureares import Iof, rigid_basis, shares, iso95, REF_OFF
from scipy.optimize import least_squares
NSET=10000; ISIG=0.63
SS=np.linalg.norm(svec(H),axis=1)**2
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
W=V[:,keep[o]]; MN=["scissor","rock","sym stretch","mixed sym","rock+antisym"]
ROCK=W[:,1]
I0=Iof(X0); s=I0.mean()/ISIG; JI,_=derivs(CELL)
rf=lambda v: float(np.sqrt((v.reshape(4,2)**2).sum(1).mean()))
cs=lambda a,b: float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
q_d=iso95(NSET,len(H))
def seq(v,q):
    n=0
    for i in range(len(q)):
        if i<len(v) and v[i]>q[i]: n+=1
        else: break
    return n
def fit_to(Itarget,sig,start,freeB=False):
    def res(v):
        X=v[:8].reshape(4,2)
        m=Iof(X)*(np.exp(-2*v[8]*SS) if freeB else 1.0)
        return np.concatenate([(Itarget-m)/sig,(bl(X)-B_ID)/SB,(ang(X)-A_ID)/SA])
    v0=np.concatenate([start.ravel(),[0.0]]) if freeB else start.ravel()
    r=least_squares(res,v0,method="lm",max_nfev=40000).x
    return r[:8].reshape(4,2),(r[8] if freeB else 0.0)
for tag,AMP in (("nothing planted",0.0),("rock 0.05 planted",0.05)):
    rng=np.random.default_rng(4100)
    Xr=X0+rng.normal(0,REF_OFF,(4,2))
    a=rng.normal(0,AMP/rf(ROCK),NSET) if AMP>0 else np.zeros(NSET)
    Iobs=np.empty((NSET,len(H)))
    for i in range(NSET): Iobs[i]=Iof(X0+(a[i]*ROCK).reshape(4,2))+rng.normal(0,s,len(H))
    Imean=Iobs.mean(0); smean=s/np.sqrt(NSET)
    print("\n=== %s ==="%tag)
    print("  mean intensity differs from the true structure's by %.3f sigma(mean) rms"%
          float(np.sqrt(np.mean(((Imean-I0)/smean)**2))))
    Xm,_=fit_to(Imean,smean,Xr)
    Xmb,dB=fit_to(Imean,smean,Xr,freeB=True)
    for nm,Xt,extra in (("refined vs mean I",Xm,""),("same, B free",Xmb," dB %+.4f A^2"%dB)):
        d=(Xt.ravel()-X0.ravel())@Pr.T
        print("  %-18s is %.4f A rms from the truth | %s%s"%(nm,rf(d),
            " ".join("%s %.2f"%(MN[i],cs(d,W[:,i])) for i in range(3)),extra))
    d0=(Xr.ravel()-X0.ravel())@Pr.T
    print("  %-18s is %.4f A rms from the truth (the fixed template used so far)"%("offset reference",rf(d0)))
    # does the template change what the maps report?
    for nm,Xt in (("offset reference",Xr),("refined vs mean I",Xm)):
        Yd=(Iobs-Iof(Xt))/s; vd,Yc=shares(Yd); u2,s2,vt2=np.linalg.svd(Yc,full_matrices=False)
        gd=(JI/s).T@vt2[0]
        print("  maps against %-18s: called %d, leading coef %.3f, cos to the rock %.3f"%(
            nm,seq(vd,q_d),float(s2[0]/np.sqrt(len(Yc))),cs(gd,ROCK)))
