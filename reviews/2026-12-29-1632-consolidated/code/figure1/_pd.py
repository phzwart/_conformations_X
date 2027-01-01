
import sys; sys.path.insert(0,".")
import numpy as np, pickle
from urea import svec
from ureago import X0, CELL, H, derivs
from ureares import Iof, rigid_basis, shares, iso95, REF_OFF
from scipy.optimize import least_squares
DCUT=2.2; NSET=1000; REPS=3; AMP=0.05      # A rms of the planted mode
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
Rg=rigid_basis(X0); Pr=np.eye(8)-Rg@Rg.T; U=np.linalg.svd(Pr)[0][:,:5]
HR=(JB/SB).T@(JB/SB)+(JA/SA).T@(JA/SA)
ev,V=np.linalg.eigh(Pr@HR@Pr); keep=np.argsort(ev)[3:]; o=np.argsort(ev[keep])
lam=ev[keep][o]; W=V[:,keep[o]]
NAMES=["1 scissor","2 rock","3 sym stretch","4 mixed","5 rock+antisym"]
PL=W[:,1]                                  # plant the rock
rms_of=lambda v: float(np.sqrt((v.reshape(4,2)**2).sum(1).mean()))
cs=lambda a,b: float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
I0=Iof(X0); s=I0[MASK].mean()/3.0
JI,_=derivs(CELL); JI=JI[MASK]
A=(JI/s).T@(JI/s); Ai,Hi=U.T@A@U,U.T@HR@U
e=U.T@PL; e/=np.linalg.norm(e)
shrink=float(e@np.linalg.inv(Ai+Hi)@Ai@e)
print("%d reflections, mean I/sigma %.2f, %d crystals x %d replicates"%(nref,I0[MASK].mean()/s,NSET,REPS))
print("planting mode 2 (rock) at %.3f A rms; predicted shrinkage under refinement %.3f"%(AMP,shrink))
print("restraint eigenvalues: %s"%" ".join("%.4g"%x for x in lam))
CONV=[]
def model(v):
    X=v[:8].reshape(4,2); return v[8]*Iof(X)[MASK]*np.exp(-2*v[9]*SS)
def refine(Iobs,Xr):
    def res(v):
        X=v[:8].reshape(4,2)
        return np.concatenate([(Iobs-model(v))/s,(bl(X)-B_ID)/SB,(ang(X)-A_ID)/SA])
    r=least_squares(res,np.concatenate([Xr.ravel(),[1.0,0.0]]),method="lm",max_nfev=20000)
    CONV.append(int(r.status>0)); return r.x
q_c=iso95(NSET,5); q_d=iso95(NSET,nref)
def seq(v,q):
    n=0
    for i in range(len(q)):
        if i<len(v) and v[i]>q[i]: n+=1
        else: break
    return n
res={}
for tag,amp in (("nothing planted",0.0),("rock planted",AMP)):
    acc=[]
    for k in range(REPS):
        rng=np.random.default_rng(1200+37*k)
        Xr=X0+rng.normal(0,REF_OFF,(4,2))
        a=rng.normal(0,amp/rms_of(PL),NSET) if amp>0 else np.zeros(NSET)
        Iobs=np.array([Iof(X0+(a[i]*PL).reshape(4,2))[MASK]+rng.normal(0,s,nref) for i in range(NSET)])
        P=np.array([refine(Iobs[i],Xr) for i in range(NSET)])
        C=(P[:,:8]-X0.ravel())@Pr.T
        vc,Cc=shares(C); _,_,vt1=np.linalg.svd(Cc,full_matrices=False)
        Yd=(Iobs-Iof(Xr)[MASK])/s; vd,Yc=shares(Yd); _,_,vt2=np.linalg.svd(Yc,full_matrices=False)
        gd=(JI/s).T@vt2[0]
        acc.append(dict(nc=seq(vc,q_c),vc=vc[:3],nd=seq(vd,q_d),vd=vd[:3],
            cos_c=cs(vt1[0],PL),cos_d=cs(gd,PL),
            proj=[float(np.std(C@W[:,i])) for i in range(3)],
            rec=float(np.std(C@PL)), spread=rms_of(C.reshape(NSET,4,2).std(0).ravel())))
    med=lambda kk: float(np.median([r[kk] for r in acc]))
    res[tag]=acc
    print("\n%s"%tag)
    print("  refined coordinates : called %s  shares %s  cos to planted %.3f  spread %.4f A"%(
        [r["nc"] for r in acc],np.round(np.median([r["vc"] for r in acc],axis=0),3).tolist(),
        med("cos_c"),med("spread")))
    print("    spread along modes 1,2,3 (A): %s"%np.round(np.median([r["proj"] for r in acc],axis=0),4).tolist())
    print("    recovered along the planted mode: %.4f A  (planted %.4f, ratio %.3f)"%(
        med("rec"),amp,med("rec")/amp if amp>0 else float("nan")))
    print("  difference maps     : called %s  shares %s  cos to planted %.3f"%(
        [r["nd"] for r in acc],np.round(np.median([r["vd"] for r in acc],axis=0),4).tolist(),med("cos_d")))
print("\nfits converged: %d of %d"%(sum(CONV),len(CONV)))
pickle.dump(dict(res=res,lam=lam,W=W,PL=PL,AMP=AMP,shrink=shrink),open("peter_design.pkl","wb"))
print("saved peter_design.pkl")
