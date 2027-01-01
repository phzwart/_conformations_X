
"""Restrained refinement on urea: each dataset refined on its own, then covariance across the
models, against the same datasets read as sigma-whitened intensity residuals.  Mirrors the design
of a large refined-model survey."""
import sys; sys.path.insert(0,".")
import numpy as np
from scipy.optimize import least_squares
from ureago import X0, CELL, H, B0, NOISE, Ical, W1, W2, SD1, SD2
from urea import dists

PAIRS=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
SIGD=np.array([0.02]*3+[0.04]*3)          # bonds tight, 1-3 distances looser: angles as distances
IDEAL=dists(X0)
NSET=200; REF_OFF=0.02                     # A rms, reference error shared by both arms

def Iof(X): return Ical(X,CELL,B0)[0]

def rigid_basis(X):
    c=[np.tile([1.,0.],4),np.tile([0.,1.],4),np.column_stack([-X[:,1],X[:,0]]).ravel()]
    return np.linalg.qr(np.column_stack(c))[0]

def make(plant,seed,amp=1.0):
    rng=np.random.default_rng(seed)
    Xr=X0+rng.normal(0,REF_OFF,(4,2))      # misspecified reference, same for both arms
    I0=Iof(X0); sig=NOISE*I0.mean()
    A=rng.normal(0,1,(NSET,2))*np.array([SD1,SD2])*amp
    if not plant: A=A*0
    Iobs=np.empty((NSET,len(H)))
    for i in range(NSET):
        X=X0+(A[i,0]*W1+A[i,1]*W2).reshape(4,2)
        Iobs[i]=Iof(X)+rng.normal(0,sig,len(H))
    return Iobs,sig,Xr,A

def refine(Iobs,sig,Xr,w):
    def res(v):
        X=v.reshape(4,2)
        return np.concatenate([(Iobs-Iof(X))/sig, np.sqrt(w)*(dists(X)-IDEAL)/SIGD])
    o=least_squares(res,Xr.ravel(),method="lm",max_nfev=6000)
    return o.x.reshape(4,2)

def shares(Y):
    Y=Y-Y.mean(0); s=np.linalg.svd(Y,full_matrices=False,compute_uv=False)
    return s**2/(s**2).sum(), Y

def iso95(n,p,k=6,sims=600,seed=7):
    rg=np.random.default_rng(seed); out=np.empty((sims,min(n-1,p,k)))
    for t in range(sims):
        G=rg.normal(size=(n,p)); G=G-G.mean(0)
        s=np.linalg.svd(G,full_matrices=False,compute_uv=False)
        v=s**2/(s**2).sum(); out[t]=v[:out.shape[1]]
    return np.quantile(out,.95,axis=0)

def arms(plant,seed,w=1.0,amp=1.0):
    Iobs,sig,Xr,A=make(plant,seed,amp)
    M=np.array([refine(Iobs[i],sig,Xr,w) for i in range(NSET)])
    R=rigid_basis(X0); Pr=np.eye(8)-R@R.T
    C=(M.reshape(NSET,8)-X0.ravel())@Pr.T               # internal displacement only
    vc,_=shares(C)
    Yd=(Iobs-Iof(Xr))/sig
    vd,_=shares(Yd)
    q_c=iso95(NSET,5); q_d=iso95(NSET,len(H))
    nc=int((vc[:len(q_c)]>q_c).sum()); nd=int((vd[:len(q_d)]>q_d).sum())
    return dict(vc=vc[:4],vd=vd[:4],nc=nc,nd=nd,q_c=q_c[:4],q_d=q_d[:4],C=C,Yd=Yd,A=A,M=M,Xr=Xr)

if __name__=="__main__":
    print("urea restrained refinement, %d datasets, bonds sigma 0.02 A, 1-3 sigma 0.04 A"%NSET)
    for plant in (False,True):
        o=arms(plant,seed=11+int(plant))
        tag="planted %.3f A rms"%(0.5*SD1) if plant else "nothing planted"
        print("\n%s"%tag)
        print("  refined models : shares %s  called %d  (isotropic 95th %s)"
              %(np.round(o["vc"],3).tolist(),o["nc"],np.round(o["q_c"],3).tolist()))
        print("  intensity data : shares %s  called %d  (isotropic 95th %s)"
              %(np.round(o["vd"],3).tolist(),o["nd"],np.round(o["q_d"],4).tolist()))


# ---------------------------------------------------------------- single mode and its maps
from urea import svec, sf, ZEL
def one_mode(plant,seed,w=1.0,amp=1.0):
    """plant the breathing mode alone"""
    rng=np.random.default_rng(seed)
    Xr=X0+rng.normal(0,REF_OFF,(4,2))
    I0=Iof(X0); sig=NOISE*I0.mean()
    a=rng.normal(0,SD1,NSET)*amp
    if not plant: a=a*0
    Iobs=np.empty((NSET,len(H)))
    for i in range(NSET):
        Iobs[i]=Iof(X0+(a[i]*W1).reshape(4,2))+rng.normal(0,sig,len(H))
    M=np.array([refine(Iobs[i],sig,Xr,w) for i in range(NSET)])
    R=rigid_basis(X0); Pr=np.eye(8)-R@R.T
    C=(M.reshape(NSET,8)-X0.ravel())@Pr.T
    vc,Cc=shares(C)
    Yd=(Iobs-Iof(Xr))/sig; vd,Yc=shares(Yd)
    u,s,vt=np.linalg.svd(Yc,full_matrices=False)
    q_c=iso95(NSET,5); q_d=iso95(NSET,len(H))
    return dict(vc=vc[:4],vd=vd[:4],nc=int((vc[:len(q_c)]>q_c).sum()),nd=int((vd[:len(q_d)]>q_d).sum()),
                q_c=q_c,q_d=q_d,comp=vt[0],C=C,M=M,Xr=Xr,a=a)

def synth(comp,Xref,n=170,half=3.2):
    """leading component carried to a real-space difference map along the reference phases"""
    _,_,ph,_=sf(H,Xref,ZEL,CELL,B0,phase=True)
    c=comp*np.exp(1j*ph); S=svec(H,CELL)
    g=np.linspace(-half,half,n); P=np.stack(np.meshgrid(g,g,indexing="xy"),-1).reshape(-1,2)
    cen=X0.mean(0); P=P+cen
    m=2*np.real(np.exp(-2j*np.pi*(P@S.T))@c)   # inverse transform: F = sum f exp(+2 pi i s.x)
    return g,m.reshape(n,n)
