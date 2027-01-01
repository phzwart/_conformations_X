
import sys; sys.path.insert(0,".")
import numpy as np
from ureares import *
from ureago import ZEL, derivs

PAIRS_=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]; SIGD_=np.array([0.02]*3+[0.04]*3)
def jac(X):
    J=np.zeros((6,8))
    for r,(i,j) in enumerate(PAIRS_):
        d=X[i]-X[j]; n=np.linalg.norm(d); u=d/n
        J[r,2*i:2*i+2]=u/SIGD_[r]; J[r,2*j:2*j+2]=-u/SIGD_[r]
    return J
HR=jac(X0).T@jac(X0)
Rg=rigid_basis(X0); Pr=np.eye(8)-Rg@Rg.T
ev,V=np.linalg.eigh(Pr@HR@Pr); keep=np.argsort(ev)[3:]
soft=V[:,keep[np.argsort(ev[keep])]]
SOFT=soft[:,0]/np.linalg.norm(soft[:,0])
cs=lambda a,b: float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
print("softest restraint mode vs the old planted mode: cos %.3f"%cs(SOFT,W1))
print("restraint eigenvalues:",np.round(np.sort(ev[keep]),1).tolist())
AMP=0.060/np.sqrt((SOFT.reshape(4,2)**2).sum(1).mean())    # 0.060 A rms along the soft mode

def run_case(plant,seed,direction):
    rng=np.random.default_rng(seed)
    Xr=X0+rng.normal(0,REF_OFF,(4,2))
    I0=Iof(X0); sig=NOISE*I0.mean()
    a=rng.normal(0,AMP,NSET)*(1.0 if plant else 0.0)
    Iobs=np.array([Iof(X0+(a[i]*direction).reshape(4,2))+rng.normal(0,sig,len(H)) for i in range(NSET)])
    M=np.array([refine(Iobs[i],sig,Xr,1.0) for i in range(NSET)])
    C=(M.reshape(NSET,8)-X0.ravel())@Pr.T
    vc,Cc=shares(C); u1,s1,vt1=np.linalg.svd(Cc,full_matrices=False)
    Yd=(Iobs-Iof(Xr))/sig; vd,Yc=shares(Yd); u2,s2,vt2=np.linalg.svd(Yc,full_matrices=False)
    q_c=iso95(NSET,5); q_d=iso95(NSET,len(H))
    def seq(v,q):
        n=0
        for i in range(len(q)):
            if i<len(v) and v[i]>q[i]: n+=1
            else: break
        return n
    sub=np.linalg.qr(vt1[:2].T)[0]; pc_soft=np.linalg.svd(sub.T@np.linalg.qr(soft[:,:2])[0],compute_uv=False)
    J,_=derivs(CELL); Jw=J/sig
    gd=Jw.T@vt2[0]
    return dict(vc=vc[:3],vd=vd[:3],nc=seq(vc,q_c),nd=seq(vd,q_d),
                pc_soft=pc_soft,cos_c1_plant=cs(vt1[0],direction),cos_d1_plant=cs(gd,direction),
                C=C,comp=vt2[0],Xr=Xr)
out={}
for plant in (False,True):
    o=run_case(plant,31+int(plant),SOFT)
    tag="planted" if plant else "empty"
    g,mp=synth(o["comp"],o["Xr"])
    out[tag+"_vc"]=o["vc"]; out[tag+"_vd"]=o["vd"]; out[tag+"_C"]=o["C"]; out[tag+"_map"]=mp
    print("\n%s (motion along the softest restraint mode)"%tag)
    print("   coordinates : shares %s  called %d  | subspace vs the two soft modes %s  | leading vs planted %.3f"%(
        np.round(o["vc"],3).tolist(),o["nc"],np.round(o["pc_soft"],3).tolist(),o["cos_c1_plant"]))
    print("   maps        : shares %s  called %d  | leading vs planted %.3f"%(
        np.round(o["vd"],4).tolist(),o["nd"],o["cos_d1_plant"]))
out["grid"]=g; out["X0"]=X0; out["SOFT"]=SOFT
np.savez("/root/claude-science-work/claude-042486f3/.cache/toy/fig1_soft.npz",**out)
print("\nsaved")
