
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
rms_of=lambda v: float(np.sqrt((v.reshape(4,2)**2).sum(1).mean()))
cs=lambda a,b: float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
I0=Iof(X0); s=I0[MASK].mean()/3.0
JI,_=derivs(CELL); JI=JI[MASK]
CONV=[]
def model(v):
    X=v[:8].reshape(4,2); return v[8]*Iof(X)[MASK]*np.exp(-2*v[9]*SS)
def refine(Iobs,Xr):
    def res(v):
        X=v[:8].reshape(4,2)
        return np.concatenate([(Iobs-model(v))/s,(bl(X)-B_ID)/SB,(ang(X)-A_ID)/SA])
    r=least_squares(res,np.concatenate([Xr.ravel(),[1.0,0.0]]),method="lm",max_nfev=20000)
    CONV.append(int(r.status>0)); return r.x
def ensemble(seed,plant,amp):
    rng=np.random.default_rng(seed)
    Xr=X0+rng.normal(0,REF_OFF,(4,2))
    a=rng.normal(0,amp/rms_of(plant),NSET) if amp>0 else np.zeros(NSET)
    Iobs=np.array([Iof(X0+(a[i]*plant).reshape(4,2))[MASK]+rng.normal(0,s,nref) for i in range(NSET)])
    P=np.array([refine(Iobs[i],Xr) for i in range(NSET)])
    return (P[:,:8]-X0.ravel())@Pr.T, Iobs, Xr
q_c=iso95(NSET,5); q_d=iso95(NSET,nref)
def seq(v,q):
    n=0
    for i in range(len(q)):
        if i<len(v) and v[i]>q[i]: n+=1
        else: break
    return n
print("%d reflections, mean I/sigma %.2f, %d crystals, single fixed structure in the null"%(nref,I0[MASK].mean()/s,NSET))
# ---- discovery: what blend does refinement invent from one fixed structure? ----
C0,_,_=ensemble(31337,W[:,0],0.0)
vc0,Cc0=shares(C0); _,_,vt0=np.linalg.svd(Cc0,full_matrices=False)
V0=vt0[0]/np.linalg.norm(vt0[0])
print("\ndiscovery ensemble (nothing moves): shares %s"%np.round(vc0[:3],3).tolist())
print("the blend refinement invents, as cosines to the restraint modes:")
print("  scissor %.2f  rock %.2f  sym stretch %.2f  mixed %.2f  rock+antisym %.2f"%tuple(cs(V0,W[:,i]) for i in range(5)))
db,da=JB@V0,JA@V0; r2=np.sqrt(2.0)
print("  bond change %s A, angle change %s deg (unit step)"%(np.round(db,3).tolist(),np.round(da,1).tolist()))
print("  symmetry-adapted: C=O %.3f, sym C-N %.3f, scissor %.1f deg, antisym C-N %.3f, rock %.1f deg"%(
    db[0],(db[1]+db[2])/r2,-(da[0]+da[1])/r2,(db[1]-db[2])/r2,(da[0]-da[1])/r2))
e=U.T@V0; e/=np.linalg.norm(e)
Ai,Hi=U.T@((JI/s).T@(JI/s))@U, U.T@HR@U
print("  predicted shrinkage of a real motion along this blend: %.3f"%float(e@np.linalg.inv(Ai+Hi)@Ai@e))
# ---- comparison: fresh null vs this blend planted ----
for AMP in (0.02,0.05):
    print("\n=== planting that same blend at %.3f A rms ==="%AMP)
    for tag,amp in (("nothing planted",0.0),("blend planted",AMP)):
        acc=[]
        for k in range(REPS):
            C,Iobs,Xr=ensemble(2000+37*k,V0,amp)
            vc,Cc=shares(C); _,_,vt1=np.linalg.svd(Cc,full_matrices=False)
            Yd=(Iobs-Iof(Xr)[MASK])/s; vd,Yc=shares(Yd); _,_,vt2=np.linalg.svd(Yc,full_matrices=False)
            gd=(JI/s).T@vt2[0]
            acc.append(dict(nc=seq(vc,q_c),vc=vc[:3],nd=seq(vd,q_d),vd=vd[:3],
                cos_c=cs(vt1[0],V0),cos_d=cs(gd,V0),rec=float(np.std(C@V0)),
                spread=rms_of(C.reshape(NSET,4,2).std(0).ravel())))
        med=lambda kk: float(np.median([r[kk] for r in acc]))
        print("  %-16s coordinates: called %s  shares %s  cos to blend %.3f  spread %.4f A  along blend %.4f A"%(
            tag,[r["nc"] for r in acc],np.round(np.median([r["vc"] for r in acc],axis=0),3).tolist(),
            med("cos_c"),med("spread"),med("rec")))
        print("  %-16s maps       : called %s  shares %s  cos to blend %.3f"%(
            "",[r["nd"] for r in acc],np.round(np.median([r["vd"] for r in acc],axis=0),4).tolist(),med("cos_d")))
print("\nfits converged: %d of %d"%(sum(CONV),len(CONV)))
pickle.dump(dict(V0=V0,W=W,lam=lam),open("blend_design.pkl","wb")); print("saved blend_design.pkl")
