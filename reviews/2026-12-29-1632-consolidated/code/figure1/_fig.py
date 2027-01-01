
import sys; sys.path.insert(0,".")
import numpy as np, pickle
from urea import svec
from ureago import X0, CELL, H, derivs
from ureares import Iof, rigid_basis, shares, iso95, REF_OFF, synth
from scipy.optimize import least_squares
DCUT=2.2; NSET=1000; AMP=0.05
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
# the maps are synthesised on the full reflection list, phased by the reference, from the
# 13 measured residuals placed back on their own indices
z={}; stats={}
for tag,amp in (("empty",0.0),("planted",AMP)):
    rng=np.random.default_rng(2000)
    Xr=X0+rng.normal(0,REF_OFF,(4,2))
    a=rng.normal(0,amp/rms_of(V0),NSET) if amp>0 else np.zeros(NSET)
    Iobs=np.array([Iof(X0+(a[i]*V0).reshape(4,2))[MASK]+rng.normal(0,s,nref) for i in range(NSET)])
    P=np.array([refine(Iobs[i],Xr) for i in range(NSET)])
    C=(P[:,:8]-X0.ravel())@Pr.T
    vc,Cc=shares(C); _,_,vt1=np.linalg.svd(Cc,full_matrices=False)
    Yd=(Iobs-Iof(Xr)[MASK])/s; vd,Yc=shares(Yd); _,_,vt2=np.linalg.svd(Yc,full_matrices=False)
    full=np.zeros(len(H)); full[MASK]=vt2[0]
    g,mp=synth(full,Xr)
    z[tag+"_C"]=C; z[tag+"_map"]=mp
    stats[tag]=dict(nc=seq(vc,q_c),vc=vc[:3],nd=seq(vd,q_d),vd=vd[:3],
                    spread=rms_of(C.reshape(NSET,4,2).std(0).ravel()),along=float(np.std(C@V0)))
    print("%-8s coords called %d share %.3f spread %.4f along blend %.4f | maps called %d share %.4f"%(
        tag,stats[tag]["nc"],vc[0],stats[tag]["spread"],stats[tag]["along"],stats[tag]["nd"],vd[0]))
z["grid"]=g; z["V0"]=V0
np.savez("fig1_blend.npz",**z); pickle.dump(stats,open("fig1_blend_stats.pkl","wb"))
print("saved fig1_blend.npz")
