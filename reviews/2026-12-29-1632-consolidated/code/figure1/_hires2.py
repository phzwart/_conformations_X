
import sys; sys.path.insert(0,".")
import numpy as np, pickle
from urea import svec
from ureago import X0, CELL, H, derivs
from ureares import Iof, rigid_basis, shares, iso95, REF_OFF, synth
from scipy.optimize import least_squares
NSET=1000; REPS=2
nref=len(H)                       # full resolution: every reflection, to 0.97 A
MASK=np.ones(nref,dtype=bool)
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
MN=["scissor","rock","sym stretch","mixed sym","rock+antisym"]
SCI,ROCK=W[:,0],W[:,1]
rms_of=lambda v: float(np.sqrt((v.reshape(4,2)**2).sum(1).mean()))
cs=lambda a,b: float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
I0=Iof(X0); JI,_=derivs(CELL)
Hi=U.T@HR@U; e=U.T@SCI; e/=np.linalg.norm(e)
# tune the noise so the data-to-restraint curvature ratio matches the earlier weak-data run
target=0.046
lo,hi=0.01,500.0
for _ in range(60):
    mid=np.sqrt(lo*hi); sg=I0.mean()/mid
    al=float(e@(U.T@((JI/sg).T@(JI/sg))@U)@e)
    if al/float(e@Hi@e)>target: hi=mid   # too strong: weaken
    else: lo=mid
ISIG=np.sqrt(lo*hi); s=I0.mean()/ISIG
al=float(e@(U.T@((JI/s).T@(JI/s))@U)@e); wl=float(e@Hi@e)
print("%d reflections to %.2f A; mean I/sigma tuned to %.2f"%(nref,1.0/np.linalg.norm(svec(H),axis=1).max(),ISIG))
print("along the scissor mode: alpha %.3g, restraint %.3g, ratio %.3f (target %.3f)"%(al,wl,al/wl,target))
print("scale and B are FIXED at their true values; %d coordinates refined"%8)
def refine(Iobs,Xr,restrain=True):
    def res(v):
        X=v.reshape(4,2); r=[(Iobs-Iof(X))/s]
        if restrain: r += [(bl(X)-B_ID)/SB,(ang(X)-A_ID)/SA]
        return np.concatenate(r)
    return least_squares(res,Xr.ravel(),method="lm",max_nfev=20000).x.reshape(4,2)
q_c=iso95(NSET,5); q_d=iso95(NSET,nref)
def seq(v,q):
    n=0
    for i in range(len(q)):
        if i<len(v) and v[i]>q[i]: n+=1
        else: break
    return n
def at_atoms(g,mp):
    return np.array([mp[int(np.argmin(np.abs(g-X0[k,1]))),int(np.argmin(np.abs(g-X0[k,0])))] for k in range(4)])
store={}
for tag,plant,AMP,RST in (("nothing",SCI,0.0,True),("nothing, no restraints",SCI,0.0,False),("rock 0.05",ROCK,0.05,True),("sym stretch 0.05",W[:,2],0.05,True)):
    accC=[]; 
    for k in range(REPS):
        rng=np.random.default_rng(3000+37*k)
        Xr=X0+rng.normal(0,REF_OFF,(4,2))
        a=rng.normal(0,AMP/rms_of(plant),NSET) if AMP>0 else np.zeros(NSET)
        Iobs=np.array([Iof(X0+(a[i]*plant).reshape(4,2))+rng.normal(0,s,nref) for i in range(NSET)])
        M=np.array([refine(Iobs[i],Xr,RST) for i in range(NSET)])
        C=(M.reshape(NSET,8)-X0.ravel())@Pr.T
        vc,Cc=shares(C); _,_,vt1=np.linalg.svd(Cc,full_matrices=False)
        Yd=(Iobs-Iof(Xr))/s; vd,Yc=shares(Yd); u2,s2,vt2=np.linalg.svd(Yc,full_matrices=False)
        accC.append((vc[:3],vt1[:3],vd[:3],s2[:3]/np.sqrt(len(Yc)),vt2[0],seq(vc,q_c),seq(vd,q_d),Xr,C))
    v=accC[0]
    print("\n--- %s ---"%tag)
    for kk in range(3):
        print("  coord comp %d  share %.3f | %s | rock %.2f sym %.2f"%(kk+1,v[0][kk],
            "  ".join("%s %.2f"%(MN[i],cs(v[1][kk],W[:,i])) for i in range(3)),
            cs(v[1][kk],ROCK),cs(v[1][kk],W[:,2])))
    print("  coords called %d (thresholds %s)"%(v[5],np.round(q_c[:3],3).tolist()))
    print("  map coefficients %s, called %d"%(np.round(v[3],3).tolist(),v[6]))
    g,mp=synth(v[4]*v[3][0],v[7]); va=at_atoms(g,mp)
    print("  leading map at atoms %s, peak %.2f, ratio %.2f"%(
        np.round(va,2).tolist(),float(np.abs(mp).max()),float(np.abs(va).max()/np.abs(mp).max())))
    store[tag]=dict(map=mp,grid=g,coefs=v[3],called_c=v[5],called_d=v[6],shares_c=v[0],shares_d=v[2])
pickle.dump(store,open("hires2.pkl","wb")); print("\nsaved hires2.pkl")
