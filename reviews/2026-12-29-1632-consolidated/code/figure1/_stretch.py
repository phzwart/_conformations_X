
import sys; sys.path.insert(0,".")
import numpy as np
from ureago import X0, CELL, H, B0, NOISE, derivs
from ureares import Iof, rigid_basis, shares, iso95, dists, NSET, REF_OFF, synth
from scipy.optimize import least_squares

BONDS=[(0,1),(0,2),(0,3)]; NAMES=["C-O","C-N1","C-N2"]
SIGB=np.array([0.02]*3)
def jacB(X,pairs,sig):
    J=np.zeros((len(pairs),8))
    for r,(i,j) in enumerate(pairs):
        d=X[i]-X[j]; u=d/np.linalg.norm(d)
        J[r,2*i:2*i+2]=u/sig[r]; J[r,2*j:2*j+2]=-u/sig[r]
    return J
Rg=rigid_basis(X0); Pr=np.eye(8)-Rg@Rg.T
cs=lambda a,b: float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
def mode(sign):
    v=np.zeros((4,2))
    for k,n in enumerate((2,3)):
        r=X0[n]-X0[0]; perp=np.array([-r[1],r[0]])
        v[n]=perp*(1.0 if k==0 else sign)
    v=Pr@v.ravel(); return v/np.linalg.norm(v)
ROCK, WIDEN = mode(+1), mode(-1)      # rock = antisymmetric, widen = symmetric
pm=lambda v: jacB(X0,[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)],np.ones(6))@v
print("rock  changes O..N1 %+.3f  O..N2 %+.3f  N1..N2 %+.3f"%tuple(pm(ROCK)[3:]))
print("widen changes O..N1 %+.3f  O..N2 %+.3f  N1..N2 %+.3f"%tuple(pm(WIDEN)[3:]))
JB=jacB(X0,BONDS,SIGB); HB=JB.T@JB
ev,V=np.linalg.eigh(Pr@HB@Pr); keep=np.argsort(ev)[3:]; o=np.argsort(ev[keep])
lam=ev[keep][o]; W=V[:,keep[o]]
print("\nstretch-only internal eigenvalues: %s"%np.round(lam,1).tolist())
null=W[:,:2]; both=np.linalg.qr(np.stack([ROCK,WIDEN],1))[0]
print("null space spans rock+widen at principal cosines %s"%np.round(
    np.linalg.svd(np.linalg.qr(null)[0].T@both,compute_uv=False),4).tolist())
rms_of=lambda v: float(np.sqrt((v.reshape(4,2)**2).sum(1).mean()))

IDEALB=np.array([np.linalg.norm(X0[i]-X0[j]) for i,j in BONDS])
def bl(X): return np.array([np.linalg.norm(X[i]-X[j]) for i,j in BONDS])
def refineB(Iobs,sig,Xr):
    def res(v):
        X=v.reshape(4,2)
        return np.concatenate([(Iobs-Iof(X))/sig,(bl(X)-IDEALB)/SIGB])
    return least_squares(res,Xr.ravel(),method="lm",max_nfev=6000).x.reshape(4,2)
q_c=iso95(NSET,5); q_d=iso95(NSET,len(H))
def seq(v,q):
    n=0
    for i in range(len(q)):
        if i<len(v) and v[i]>q[i]: n+=1
        else: break
    return n
def one(amp,seed,arrays=False):
    rng=np.random.default_rng(seed)
    Xr=X0+rng.normal(0,REF_OFF,(4,2))
    I0=Iof(X0); sig=NOISE*I0.mean()
    a=rng.normal(0,amp/rms_of(ROCK),NSET) if amp>0 else np.zeros(NSET)
    Iobs=np.array([Iof(X0+(a[i]*ROCK).reshape(4,2))+rng.normal(0,sig,len(H)) for i in range(NSET)])
    M=np.array([refineB(Iobs[i],sig,Xr) for i in range(NSET)])
    C=(M.reshape(NSET,8)-X0.ravel())@Pr.T
    vc,Cc=shares(C); _,_,vt1=np.linalg.svd(Cc,full_matrices=False)
    Yd=(Iobs-Iof(Xr))/sig; vd,Yc=shares(Yd); _,_,vt2=np.linalg.svd(Yc,full_matrices=False)
    J,_=derivs(CELL); gd=(J/sig).T@vt2[0]
    nc=seq(vc,q_c)
    sub=np.linalg.qr(vt1[:max(nc,2)].T)[0]
    out=dict(nc=nc,vc1=vc[0],cos_rock=cs(vt1[0],ROCK),cos_widen=cs(vt1[0],WIDEN),
             pc=np.linalg.svd(sub[:,:2].T@both,compute_uv=False),
             nd=seq(vd,q_d),vd1=vd[0],cos_d=cs(gd,ROCK),
             spread=rms_of(C.reshape(NSET,4,2).std(0).ravel()))
    if arrays:
        g,mp=synth(vt2[0],Xr); out["C"]=C; out["map"]=mp; out["grid"]=g
    return out
z={}
for tag,amp in (("empty",0.0),("planted",0.008)):
    R=[one(amp,500+41*k,arrays=(k==0)) for k in range(20)]
    med=lambda k: float(np.median([r[k] for r in R]))
    cnt=lambda k: np.bincount([r[k] for r in R],minlength=4).tolist()
    pc=np.median(np.array([r["pc"] for r in R]),axis=0)
    print("\n%s (rock planted %.3f A rms), stretch-only restraints"%(tag,amp))
    print("  coordinates: called %s  share %.3f  cos rock %.3f  cos widen %.3f  pair spans %s  spread %.4f A"%(
        cnt("nc"),med("vc1"),med("cos_rock"),med("cos_widen"),np.round(pc,3).tolist(),med("spread")))
    print("  maps       : called %s  share %.4f  cos rock %.3f"%(cnt("nd"),med("vd1"),med("cos_d")))
    z[tag+"_C"]=R[0]["C"]; z[tag+"_map"]=R[0]["map"]
z["grid"]=R[0]["grid"]; z["ROCK"]=ROCK; z["WIDEN"]=WIDEN
np.savez("fig1_stretch.npz",**z); print("\nsaved fig1_stretch.npz")
