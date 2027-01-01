
import sys; sys.path.insert(0,".")
import numpy as np, pickle
from urea import svec
from ureago import X0, CELL, H, derivs
from ureares import Iof, rigid_basis, shares, iso95, REF_OFF
from scipy.optimize import least_squares
DCUT=2.2; NSET=1000; REPS=3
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
Rg=rigid_basis(X0); Pr=np.eye(8)-Rg@Rg.T
V0=pickle.load(open("blend_design.pkl","rb"))["V0"]
rms_of=lambda v: float(np.sqrt((v.reshape(4,2)**2).sum(1).mean()))
cs=lambda a,b: float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
I0=Iof(X0); s=I0[MASK].mean()/3.0
JI,_=derivs(CELL); JI=JI[MASK]
def model(v):
    X=v[:8].reshape(4,2); return v[8]*Iof(X)[MASK]*np.exp(-2*v[9]*SS)
def refine(Iobs,Xr):
    def res(v):
        X=v[:8].reshape(4,2)
        return np.concatenate([(Iobs-model(v))/s,(bl(X)-B_ID)/SB,(ang(X)-A_ID)/SA])
    return least_squares(res,np.concatenate([Xr.ravel(),[1.0,0.0]]),method="lm",max_nfev=20000).x
q_c=iso95(NSET,5); q_d=iso95(NSET,nref)
def seq(v,q):
    n=0
    for i in range(len(q)):
        if i<len(v) and v[i]>q[i]: n+=1
        else: break
    return n
print("planted | coordinates                          | difference maps")
print("  (A)   | called  share  along blend  spread   | called   share   rms coef  cos")
for AMP in (0.0,0.05,0.10,0.20,0.40):
    acc=[]
    for k in range(REPS):
        rng=np.random.default_rng(2000+37*k)
        Xr=X0+rng.normal(0,REF_OFF,(4,2))
        a=rng.normal(0,AMP/rms_of(V0),NSET) if AMP>0 else np.zeros(NSET)
        Iobs=np.array([Iof(X0+(a[i]*V0).reshape(4,2))[MASK]+rng.normal(0,s,nref) for i in range(NSET)])
        P=np.array([refine(Iobs[i],Xr) for i in range(NSET)])
        C=(P[:,:8]-X0.ravel())@Pr.T
        vc,Cc=shares(C); _,_,vt1=np.linalg.svd(Cc,full_matrices=False)
        Yd=(Iobs-Iof(Xr)[MASK])/s; vd,Yc=shares(Yd)
        u2,s2,vt2=np.linalg.svd(Yc,full_matrices=False)
        gd=(JI/s).T@vt2[0]
        acc.append((seq(vc,q_c),vc[0],float(np.std(C@V0)),rms_of(C.reshape(NSET,4,2).std(0).ravel()),
                    seq(vd,q_d),vd[0],float(s2[0]/np.sqrt(len(Yc))),cs(gd,V0)))
    m=np.median(np.array(acc),axis=0)
    print(" %5.2f  |  %4.1f   %.3f     %.4f     %.4f   |  %4.1f    %.4f    %.3f   %.3f"%(
        AMP,m[0],m[1],m[2],m[3],m[4],m[5],m[6],m[7]))
