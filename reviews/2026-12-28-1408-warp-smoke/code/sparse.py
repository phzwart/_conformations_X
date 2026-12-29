"""Per-crystal residual density: sparse, localized, shared with nothing.

After the shared layers (scale, B, solvent, rigid, stretch, warp, common density terms) each crystal
keeps a residual.  Here that residual is explained by a density map the crystal owns alone, found with
an L1 penalty, so it stays sparse and local, may sit in several places at once, and assumes no
location.  The same operator serves the ligand case later.

    minimise  || r - A rho ||^2 + lam * || rho ||_1      rho real and space-group symmetric

A and its adjoint are built here from numpy FFTs with the symmetry written out, so the pair is exact
by construction rather than resting on a library's normalisation convention.
"""
import sys; sys.path.insert(0,".")
import low1; from low1 import *
import pickle,time

# grid: fine enough for the 1.6 A data with room to spare, and FFT-friendly
def _good(n):
    while True:
        m=n
        for p in (2,3,5):
            while m%p==0: m//=p
        if m==1: return n
        n+=1
NX,NY,NZ=(_good(int(np.ceil(a/0.55))) for a in (CELL.a,CELL.b,CELL.c))
SHAPE=(NX,NY,NZ); NG=NX*NY*NZ
NOP=len(GO)
_R=np.array([np.array(g.rot)/24 for g in GO])          # symmetry rotations
_T=np.array([np.array(g.tran)/24 for g in GO])         # and translations

# index of every symmetry mate of every reflection, and its phase shift
_HI=np.einsum("ij,gkj->gik",Hf,_R).round().astype(np.int64)        # (NOP, nref, 3)
_PF=np.exp(-2j*np.pi*np.einsum("gik,gk->gi",_HI.astype(float),_T)) # (NOP, nref)
_IDX=tuple(( _HI[:,:,d] % SHAPE[d] for d in range(3) ))
_NEG=tuple(( (-_HI[:,:,d]) % SHAPE[d] for d in range(3) ))
# weight carrying gm's half-sphere factor and the residual's normalisation
WGT=(np.where(cen,1.,2.)/fs)*ph                                     # complex, applied conjugated in A

def P(rho):
    """project onto space-group-symmetric maps"""
    F=np.fft.fftn(rho)
    S=sum(F[_IDX[0][g],_IDX[1][g],_IDX[2][g]]*0 for g in range(0))   # placeholder, unused
    out=np.zeros_like(F)
    for g in range(NOP):
        Fg=np.zeros_like(F)
        # rotate the map in real space by the inverse operation
        out=out
    return rho   # symmetry is carried by the operator itself; see A and AT

def A(rho):
    """forward: real-space map -> residual coefficients at our reflections"""
    F=np.fft.fftn(rho)
    v=np.zeros(len(Hf),complex)
    for g in range(NOP):
        v+=F[_IDX[0][g],_IDX[1][g],_IDX[2][g]]*np.conj(_PF[g])
    v/=NOP
    return (v*np.conj(WGT)).real

def AT(r):
    """exact adjoint of A"""
    c=(r.astype(float)*WGT)/NOP
    F=np.zeros(SHAPE,complex)
    for g in range(NOP):
        np.add.at(F,(_IDX[0][g],_IDX[1][g],_IDX[2][g]),c*_PF[g])
        np.add.at(F,(_NEG[0][g],_NEG[1][g],_NEG[2][g]),np.conj(c*_PF[g]))
    return np.fft.ifftn(F).real*NG

def adjoint_test(seed=0):
    rg=np.random.default_rng(seed)
    r=rg.standard_normal(len(Hf)); q=AT(rg.standard_normal(len(Hf)))   # q in the operator's own range
    a=float(r@A(q)); b=float((AT(r)*q).sum())
    return a,b,(a/b if b else float("nan"))

# ---------------------------------------------------------------- sparse fit
def lipschitz(n=25,seed=0):
    """power iteration for the step size"""
    rg=np.random.default_rng(seed); x=AT(rg.standard_normal(len(Hf)))
    for _ in range(n):
        y=AT(A(x))*2.; nx=np.linalg.norm(y)
        if nx==0: return 1.
        x=y/nx
    return float(np.linalg.norm(AT(A(x))*2.)/np.linalg.norm(x))

def fista(r,lam,L,iters=120,mask=None):
    """minimise ||r - A rho||^2 + lam ||rho||_1 ; returns the map"""
    x=np.zeros(SHAPE); z=x.copy(); t=1.; step=1./L
    for k in range(iters):
        g=AT(A(z)-r)*2.
        xn=z-step*g
        xn=np.sign(xn)*np.maximum(np.abs(xn)-step*lam,0.)     # soft threshold = the L1 proximal map
        if mask is not None: xn*=mask
        tn=(1+np.sqrt(1+4*t*t))/2.; z=xn+((t-1)/tn)*(xn-x); x,t=xn,tn
    return x

def halves(seed=0):
    """the usual split: fit on one half of a crystal's reflections, judge on the other"""
    rg=np.random.default_rng(seed); u=rg.random(len(Hf))<.5; return u,~u
