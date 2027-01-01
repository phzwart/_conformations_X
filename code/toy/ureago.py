"""Urea: two planted internal modes, recovered from the residual maps.

Mode 1 symmetric (breathing: both N in, O out) and mode 2 antisymmetric (rocking: one C-N out, the
other in) come from the two parity families of urea's own mirror, so they are orthogonal by symmetry.
Planted with independent per-crystal amplitudes at deliberately unequal variances.

With two modes at independent amplitudes the data identify the 2D SUBSPACE they span, not the
individual directions: any rotation inside that plane fits equally well.  So the headline number is
the principal cosines between the recovered leading 2D subspace and the planted one, against a null
from random 2D subspaces.  Individual per-mode cosines are reported too.
"""
import sys; sys.path.insert(0,".")
import numpy as np, urea
from urea import *
from scipy.optimize import least_squares

ORI,F0x,F0y=np.load("urea_setup.npy"); FRAC=(F0x,F0y)
DMIN=0.95; B0=12.0; NC=120
CELL_SD=0.012; SCALE_SD=0.08; BVAR_SD=1.5; SOL_K=0.35; SOL_B=40.0; NOISE=0.04
SD1=0.12; SD2=0.0759                      # variance ratio 2.5; rms displacement 0.060 and 0.038 A
X0=build(orient=ORI); W1,W2=modes(X0); W=np.column_stack([W1,W2])
H=hkl_for(CELL,DMIN)
def cell_of(eps): return (CELL[0]*(1+eps),CELL[1]*(1+eps),CELL[2])

def Ical(X,cell,B): return sf(H,X,ZEL,cell,B)
def build_set(seed=0,scale=1.0,plant=True,rho=0.0):
    rg=np.random.default_rng(seed)
    eps=rg.normal(0,CELL_SD,NC); ks=np.exp(rg.normal(0,SCALE_SD,NC)); dB=rg.normal(0,BVAR_SD,NC)
    if plant:
        z1=rg.normal(0,1,NC); z2=rho*z1+np.sqrt(max(1-rho**2,0))*rg.normal(0,1,NC)
        a1=scale*SD1*z1; a2=scale*SD2*z2
    else: a1=np.zeros(NC); a2=np.zeros(NC)
    I=[]
    for n in range(NC):
        X=X0+ (a1[n]*W1+a2[n]*W2).reshape(4,2)
        v,s2=Ical(X,cell_of(eps[n]),B0+dB[n])
        I.append(ks[n]*(v+SOL_K*np.exp(-SOL_B*s2/4)*v.mean()))
    I=np.array(I); sig=NOISE*I.mean(0); I=I+rg.normal(0,1,I.shape)*sig
    return dict(I=I,sig=sig,eps=eps,a1=a1,a2=a2,ks=ks,dB=dB,nref=len(H))

def derivs(cell):
    """dI/dx for every atomic coordinate, at the reference"""
    S=svec(H,cell); s2=(S**2).sum(1); f=ZEL[None,:]*np.exp(-B0*s2[:,None]/4)
    E=f*np.exp(2j*np.pi*(S@X0.T)); F=E.sum(1); J=np.zeros((len(S),8))
    for j in range(4):
        dF=2j*np.pi*E[:,j][:,None]*S
        J[:,2*j:2*j+2]=2*np.real(np.conj(F)[:,None]*dF)
    return J,s2

def fit_one(Iobs,sig,eps,fit_def):
    cell=cell_of(eps); I0,s2=Ical(X0,cell,B0); sol=np.exp(-SOL_B*s2/4)*I0.mean()
    J,_=derivs(cell); D1=J@W1; D2=J@W2
    def pred(p):
        q=p[0]*(I0*np.exp(-p[1]*s2/4)+p[2]*sol)
        return q+p[0]*(p[3]*D1+p[4]*D2) if fit_def else q
    p0=np.r_[1.,0.,SOL_K,0.,0.] if fit_def else np.r_[1.,0.,SOL_K]
    r=least_squares(lambda p:(pred(p)-Iobs)/sig,p0,method="lm",max_nfev=6000)
    return (Iobs-pred(r.x))/sig, r.x

def analyse(D,fit_def=False,seed=0,K=2):
    Y=np.zeros((NC,D["nref"])); P=[]
    for n in range(NC):
        y,p=fit_one(D["I"][n],D["sig"],D["eps"][n],fit_def); Y[n]=y; P.append(p)
    Y=Y-Y.mean(0); P=np.array(P)
    u,s,vt=np.linalg.svd(Y,full_matrices=False); var=s**2/(s**2).sum()
    J,_=derivs(CELL); Jw=J/D["sig"][:,None]
    G=np.column_stack([Jw.T@vt[i] for i in range(K)])
    Gq=np.linalg.qr(G)[0]
    pc=np.linalg.svd(Gq.T@W,compute_uv=False)
    cos1=abs(float(Gq[:,0]@W1))/max(np.linalg.norm(Gq[:,0]),1e-12)
    g1=Jw.T@vt[0]; g2=Jw.T@vt[1]
    cs=lambda a,b: float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
    rg=np.random.default_rng(300+seed)
    nullpc=np.array([np.linalg.svd(np.linalg.qr(rg.normal(size=(8,K)))[0].T@W,compute_uv=False) for _ in range(400)])
    q=vt[0]**2
    return dict(var=var[:4],pc=pc,
                c1_m1=cs(g1,W1),c1_m2=cs(g1,W2),c2_m1=cs(g2,W1),c2_m2=cs(g2,W2),
                r1_a1=abs(np.corrcoef(u[:,0]*s[0],D["a1"])[0,1]) if D["a1"].std()>0 else float("nan"),
                r1_a2=abs(np.corrcoef(u[:,0]*s[0],D["a2"])[0,1]) if D["a2"].std()>0 else float("nan"),
                r2_a1=abs(np.corrcoef(u[:,1]*s[1],D["a1"])[0,1]) if D["a1"].std()>0 else float("nan"),
                r2_a2=abs(np.corrcoef(u[:,1]*s[1],D["a2"])[0,1]) if D["a2"].std()>0 else float("nan"),
                resid=float(np.sqrt((Y**2).mean())),top3=float(np.sort(q)[-3:].sum()),
                nullpc_med=np.median(nullpc,0),nullpc_95=np.quantile(nullpc,.95,axis=0),
                par=P)
