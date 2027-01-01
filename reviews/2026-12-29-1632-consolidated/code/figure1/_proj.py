
import sys; sys.path.insert(0,".")
import numpy as np
from urea import svec
from ureago import X0, CELL, H, derivs
from ureares import Iof, rigid_basis, shares, iso95, REF_OFF
from scipy.optimize import least_squares
NSET=1000; ISIG=0.63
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
lam=ev[keep][o]; W=V[:,keep[o]]
MN=["scissor","rock","sym stretch","mixed sym","rock+antisym"]
SCI,ROCK,SYM=W[:,0],W[:,1],W[:,2]
I0=Iof(X0); s=I0.mean()/ISIG; JI,_=derivs(CELL)
cs=lambda a,b: float(a@b/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
# --- 1. is the symmetric stretch the same thing to the data as B or scale? ---
dI_sym=JI@SYM
dI_B  =-2*SS*I0            # d/dB of I*exp(-2 B s^2) at B offset 0
dI_k  = I0                 # d/d(scale)
print("correlation of the intensity change from each, over %d reflections"%len(H))
print("  sym stretch vs B      %.4f"%cs(dI_sym,dI_B))
print("  sym stretch vs scale  %.4f"%cs(dI_sym,dI_k))
M=np.stack([dI_B,dI_k],1)
res=dI_sym-M@np.linalg.lstsq(M,dI_sym,rcond=None)[0]
print("  fraction of the sym-stretch signal NOT explained by B and scale together: %.4f"%
      float(np.linalg.norm(res)/np.linalg.norm(dI_sym)))
for nm,v in (("scissor",SCI),("rock",ROCK)):
    d=JI@v; r=d-M@np.linalg.lstsq(M,d,rcond=None)[0]
    print("  %-8s vs B %.4f, vs scale %.4f, unexplained %.4f"%(nm,cs(d,dI_B),cs(d,dI_k),
          float(np.linalg.norm(r)/np.linalg.norm(d))))
# --- 2. redo the coordinate analysis with the scale-like direction projected out ---
U5=np.linalg.svd(Pr)[0][:,:5]
e=U5.T@SYM; e/=np.linalg.norm(e)
Pn=U5@(np.eye(5)-np.outer(e,e))@U5.T      # internal, minus the scale-like direction
def refine(Iobs,Xr):
    def res(v):
        X=v.reshape(4,2)
        return np.concatenate([(Iobs-Iof(X))/s,(bl(X)-B_ID)/SB,(ang(X)-A_ID)/SA])
    return least_squares(res,Xr.ravel(),method="lm",max_nfev=20000).x.reshape(4,2)
q5=iso95(NSET,5); q4=iso95(NSET,4)
def seq(v,q):
    n=0
    for i in range(len(q)):
        if i<len(v) and v[i]>q[i]: n+=1
        else: break
    return n
print("\n%-14s %-26s | %s"%("arm","with the stretch kept","with the stretch projected out"))
for tag,plant,AMP in (("nothing",ROCK,0.0),("rock 0.05",ROCK,0.05)):
    rng=np.random.default_rng(3000)
    Xr=X0+rng.normal(0,REF_OFF,(4,2))
    rf=lambda v: float(np.sqrt((v.reshape(4,2)**2).sum(1).mean()))
    a=rng.normal(0,AMP/rf(plant),NSET) if AMP>0 else np.zeros(NSET)
    Iobs=np.array([Iof(X0+(a[i]*plant).reshape(4,2))+rng.normal(0,s,len(H)) for i in range(NSET)])
    M2=np.array([refine(Iobs[i],Xr) for i in range(NSET)])
    for lbl,PP,q in (("kept",Pr,q5),("projected",Pn,q4)):
        C=(M2.reshape(NSET,8)-X0.ravel())@PP.T
        vc,Cc=shares(C); _,_,vt=np.linalg.svd(Cc,full_matrices=False)
        n=seq(vc,q)
        ident=lambda k: " ".join("%s %.2f"%(MN[i],abs(cs(vt[k],W[:,i]))) for i in range(3))
        print("%-14s %-9s called %d share %.3f | %s"%(tag if lbl=="kept" else "",lbl,n,vc[0],ident(0)))
        print("%-14s %-9s          2nd  %.3f | %s"%("","",vc[1],ident(1)))
