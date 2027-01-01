
import sys; sys.path.insert(0,".")
import numpy as np, pickle
from urea import svec
from ureago import X0, CELL, H, derivs
from ureares import Iof, rigid_basis, shares, iso95, REF_OFF
ISIG=0.63; REPS=20
SS=np.linalg.norm(svec(H),axis=1)**2
BONDS=[(0,1),(0,2),(0,3)]; ANG=[(1,0,2),(1,0,3),(2,0,3)]
def bl(X): return np.array([np.linalg.norm(X[i]-X[j]) for i,j in BONDS])
def ang(X):
    o=[]
    for i,c,j in ANG:
        u=X[i]-X[c]; v=X[j]-X[c]
        o.append(np.degrees(np.arccos(np.clip(u@v/(np.linalg.norm(u)*np.linalg.norm(v)),-1,1))))
    return np.array(o)
def num_jac(f,eps=1e-6):
    b=f(X0); J=np.zeros((len(b),8))
    for c in range(8):
        d=np.zeros(8); d[c]=eps
        J[:,c]=(f((X0.ravel()+d).reshape(4,2))-f((X0.ravel()-d).reshape(4,2)))/(2*eps)
    return J
JB,JA=num_jac(bl),num_jac(ang)
Rg=rigid_basis(X0); Pr=np.eye(8)-Rg@Rg.T
HR=(JB/0.02).T@(JB/0.02)+(JA/2.0).T@(JA/2.0)
ev,V=np.linalg.eigh(Pr@HR@Pr); keep=np.argsort(ev)[3:]; o=np.argsort(ev[keep])
W=V[:,keep[o]]; ROCK=W[:,1]
I0=Iof(X0); s=I0.mean()/ISIG; JI,_=derivs(CELL)
rf=lambda v: float(np.sqrt((v.reshape(4,2)**2).sum(1).mean()))
cs=lambda a,b: float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
# precompute the per-crystal intensity for a given amplitude cheaply
def run(n,amp,seed):
    rng=np.random.default_rng(seed)
    Xr=X0+rng.normal(0,REF_OFF,(4,2))
    a=rng.normal(0,amp/rf(ROCK),n) if amp>0 else np.zeros(n)
    I=np.empty((n,len(H)))
    for i in range(n): I[i]=Iof(X0+(a[i]*ROCK).reshape(4,2))
    I+=rng.normal(0,s,(n,len(H)))
    Yd=(I-Iof(Xr))/s; vd,Yc=shares(Yd); u2,s2,vt2=np.linalg.svd(Yc,full_matrices=False)
    q=iso95(n,len(H))
    k=0
    for i in range(len(q)):
        if i<len(vd) and vd[i]>q[i]: k+=1
        else: break
    return k,float(s2[0]/np.sqrt(len(Yc))),cs((JI/s).T@vt2[0],ROCK)
AMPS=[0.0,0.05,0.10,0.20]
NS=[34,100,300,1000,3000,10000]
print("rows: crystals. columns: share of %d replicates in which at least one component is called"%REPS)
print("%8s | %s"%("crystals"," ".join("%12s"%("%.2f A"%A if A>0 else "nothing") for A in AMPS)))
res={}
for n in NS:
    row=[]
    for A in AMPS:
        out=[run(n,A,7000+91*r) for r in range(REPS)]
        called=np.array([o[0] for o in out]); coef=np.array([o[1] for o in out]); co=np.array([o[2] for o in out])
        row.append((float((called>0).mean()),float(np.median(coef)),float(np.median(co)),float(np.median(called))))
        res[(n,A)]=out
    print("%8d | %s"%(n," ".join("%11.0f%%"%(100*x[0]) for x in row)))
print("\nmedian leading coefficient")
print("%8s | %s"%("crystals"," ".join("%12s"%("%.2f A"%A if A>0 else "nothing") for A in AMPS)))
for n in NS:
    print("%8d | %s"%(n," ".join("%12.3f"%res2 for res2 in
        [float(np.median([o[1] for o in res[(n,A)]])) for A in AMPS])))
print("\nmedian cosine of the leading component to the planted rock")
for n in NS:
    print("%8d | %s"%(n," ".join("%12.2f"%float(np.median([o[2] for o in res[(n,A)]])) for A in AMPS)))
pickle.dump(res,open("n_scaling.pkl","wb")); print("\nsaved n_scaling.pkl")
