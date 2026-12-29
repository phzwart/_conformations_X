"""Four atoms with varying cells, scale, B and solvent: can a restricted basis still identify motion?

The clean four-atom case holds everything but the motion constant.  Real crystals differ in cell,
packing, hydration and disorder, and the question the series rests on is whether a displacement basis
separates motion from those, where an unrestricted analysis of the same data cannot.

Each dataset carries: a cell of its own, a molecular strain coupled to that cell (the cell follows the
geometry, not the reverse), an independent shear of its own, a scale, an overall B, and a solvent term.
Recovered against the truth two ways: the displacement basis, and unrestricted PPCA.
"""
import sys; sys.path.insert(0,".")
import numpy as np, restraint_toy as toy

NC=120              # crystals
DMIN=1.4
B0=12.0
CELL_SD=0.012       # fractional cell variation, about what Mac1 shows in c
ALPHA=0.45          # share of the cell strain the molecule takes up, as measured on the authors' models
SHEAR_SD=0.06       # the real motion, A rms
SCALE_SD=0.08
BVAR_SD=1.5
SOL_K=0.35
SOL_B=40.0
NOISE=0.04

def hkl_set(dmin=DMIN,L=6.0):
    """one reflection list, shared by every crystal, as the real series uses"""
    return np.array([(h,k) for h in range(-12,13) for k in range(-12,13)
                     if (h>0 or (h==0 and k>0)) and np.hypot(h,k)/L<=1/dmin],float)

HKL=hkl_set()

def intens(hkl,L,B,x):
    """intensity at fixed indices, in a cell of side L"""
    S=hkl/L; s2=(S**2).sum(1); f=6.0*np.exp(-B*s2/4)
    F=(f[:,None]*np.exp(2j*np.pi*S@x.reshape(4,2).T)).sum(1)
    return np.abs(F)**2, s2

def build(seed=0):
    rg=np.random.default_rng(seed)
    eps=rg.normal(0,CELL_SD,NC)                 # cell strain per crystal
    a=rg.normal(0,SHEAR_SD,NC)                  # the real motion, independent of the cell
    ks=np.exp(rg.normal(0,SCALE_SD,NC)); dB=rg.normal(0,BVAR_SD,NC)
    X=np.array([ (toy.x0.reshape(4,2)*(1.0+ALPHA*eps[n]) + (a[n]*toy.SHEAR).reshape(4,2)).ravel()
                 for n in range(NC) ])
    I=[]
    for n in range(NC):
        v,s2=intens(HKL,6.0*(1.0+eps[n]),B0+dB[n],X[n])
        sol=SOL_K*np.exp(-SOL_B*s2/4)*v.mean()
        I.append(ks[n]*(v+sol))
    I=np.array(I); sig=NOISE*I.mean(0)
    I=I+rg.normal(0,1,I.shape)*sig
    return dict(I=I,sig=sig,eps=eps,a=a,ks=ks,dB=dB,X=X,nref=len(HKL),
                s2=(HKL/6.0).__pow__(2).sum(1))

def disp_basis(D):
    """directions in intensity space reachable by moving the atoms of the reference"""
    fw=toy.Forward(DMIN,B0,L=6.0)
    J=fw.J(toy.x0)
    assert len(J)==D["nref"], (len(J),D["nref"])
    basis=np.column_stack(toy.INTERNAL+[toy.ROT])
    return J@basis, fw

def recover(D):
    Y=np.log(np.maximum(D["I"],1e-9)); Y=Y-Y.mean(0)
    D_,fw=disp_basis(D)
    # nuisance: scale (constant) and B (s2), which is what an unrestricted analysis will find first
    nu=np.column_stack([np.ones(D["nref"]),D["s2"]])
    Qn=np.linalg.qr(nu)[0]
    out={}
    # (a) unrestricted: PPCA straight on the differences
    u,s,vt=np.linalg.svd(Y,full_matrices=False)
    out["ppca_dir"]=vt[0]; out["ppca_amp"]=u[:,0]*s[0]
    out["ppca_var"]=(s**2/ (s**2).sum())[:4]
    # (b) restricted: project out the nuisance, then onto the displacement basis
    Yp=Y-(Y@Qn)@Qn.T
    Dp=D_-Qn@(Qn.T@D_)
    coef=np.linalg.lstsq(Dp,Yp.T,rcond=None)[0].T          # (NC, nmodes)
    u2,s2_,vt2=np.linalg.svd(coef-coef.mean(0),full_matrices=False)
    out["disp_mode"]=vt2[0]; out["disp_amp"]=u2[:,0]*s2_[0]
    out["disp_var"]=(s2_**2/(s2_**2).sum())[:4]
    return out
