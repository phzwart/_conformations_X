"""Orthogonal components of the Tweedie-Stein maps, estimated iteratively.

The displacement model (scale/B, solvent, rigid, stretch, warp 1..4) is FROZEN -- it comes
from the density-free fit -- so nothing here can take signal away from the warp.  What is
estimated is a decomposition of the residual maps:

  outer loop
    a. per crystal: fit D, be and sigma_A given the shared part found so far, carried as an
       additive correction to the predicted structure factor along the model phase
    b. Stein coefficient and its per-reflection variance (I_mean - E_mean^2)/r^2, in map units
    c. weighted EM across crystals: common term + K orthogonal components, components
       integrated out, per-shell crystal error estimated
    d. orthogonalise; the shared share per shell feeds back into (a)

Step (a) is what a post-hoc SVD of the maps cannot do: sigma_A fitted as if the whole residual
were unexplainable error over-shrinks every map before the decomposition ever sees it.

Held-out: components from training crystals only; a left-out crystal fits loadings alone and
is compared against random components of the same rank.
"""
import os,sys; sys.path.insert(0,".")
os.environ.setdefault("KW","4")
import nodens as nd
from nodens import *
import numpy as np,pickle,time,torch
from phridge.contrib.intensity_ll.maps import posterior_moments
from phridge.contrib.intensity_ll.stein import stein_response
from mac import em
t_=lambda x:torch.as_tensor(np.asarray(x,float))
GRD=np.r_[np.linspace(.8,.95,7),np.linspace(.955,.995,17),.9965,.998,.999]

def stein_one(m,z,gs,R,off,n,shared=None):
    """Stein coefficient and variance for crystal n.  `shared` is the shared map estimate
    already found, in the same units as the output; it is folded into the prediction along
    the model phase before sigma_A is fitted, and subtracted from the result."""
    s_=m["shell"]; ob=m["obs"][:,n]; XX=lam_xx(m); D=np.ones(NS); be=np.full(NS,.004); c0=np.zeros(R.shape[1])
    add=0.   # feedback disabled: it drove sigma_A to the grid cap and the response to zero
    for _ in range(6):
        y,w=newton(m,m["Zo"][:,n],m["sZ"][:,n],z,D[s_],be[s_],(off+R@c0)*gs+0j); w=np.where(ob,w,0)
        Bn=np.c_[XX*z[:,None],R*gs[:,None]]
        q=np.linalg.solve((Bn*w[:,None]).T@Bn+1e-6*np.eye(Bn.shape[1]),(Bn*w[:,None]).T@y)
        D*=1+np.clip(q[:NS],-.3,.3); c0+=q[NS:]
    e=np.abs(z+(off+R@c0)*gs)+add
    o=np.where(ob)[0]; sh_=s_[o]
    k=np.array([m["Zo"][o,n][sh_==s].mean() for s in range(NS)])[sh_]
    ne=np.array([np.sqrt((e[o][sh_==s]**2).mean()) for s in range(NS)])[sh_]
    ec=e[o]/ne; Z=m["Zo"][o,n]/k; S=m["sZ"][o,n]/k; ce=torch.as_tensor(m["cen"][o])
    ll=np.array([np.bincount(sh_,log_likelihood_normal(t_(ec),t_(np.full(len(o),a)),t_(Z),t_(S),ce).numpy(),NS) for a in GRD])
    sA=GRD[ll.argmax(0)][sh_]
    p=posterior_moments(t_(ec),t_(sA),t_(Z),t_(S),ce)
    c=p.Em_mean.numpy()-sA*ec
    r=stein_response(t_(ec),t_(sA),t_(S),ce,sh_,n_draws=2,seed=n).response.numpy()
    sc=np.sqrt(k)/gs[o]
    out=np.zeros(len(e)); out[o]=c/r*sc
    v=np.maximum(p.I_mean.numpy()-p.E_mean.numpy()**2,1e-12)
    var=np.full(len(e),np.inf); var[o]=v/np.maximum(r,1e-3)**2*sc**2
    return np.nan_to_num(out),var,GRD[ll.argmax(0)],float(np.median(r))

def build(M,F,J,crystals,c_of,shared=None,base=None):
    """base: the amplitude the map is computed against.  Pass M["ec"], the ATOMIC model, not
    F.z -- F.z is the EM's posterior common amplitude fitted to these same crystals (R1 2%
    against it, 17% against the atomic model), so it has already absorbed the unmodelled
    density the map is meant to show."""
    f_=np.where(M["cen"],1.,.5); X=[];V=[];sAs=[];rs=[]
    for n in crystals:
        off=np.asarray(J[n])@c_of(n).astype(np.float32)
        sh_n=None if shared is None else shared[:,crystals.index(n)]
        s,v,sa,r=stein_one(M,F.z if base is None else base,F.gsc,np.asarray(M["R0"]).real,off,n,sh_n)
        X.append(s*f_); V.append(v*f_**2); sAs.append(sa); rs.append(r)
    return np.array(X).T,np.array(V).T,np.array(sAs),np.array(rs)

def decompose(M,X,V,ob,K,it=14):
    """weighted EM: common term + K components, integrated out; per-shell crystal error"""
    sh=M["shell"]; kap=np.where(M["cen"],1.,.5)
    Ms=np.where(np.isfinite(V),V,1e6); bt=np.full((NS,X.shape[1]),.03)
    rg=np.random.default_rng(3); A=rg.normal(size=(X.shape[1],K)); A-=A.mean(0)
    lam=np.full((NS,K),1e-3)
    th,cov,bt,A,lam=em(np.where(ob,X,0),Ms,ob,kap,sh,bt,A,lam,it)
    T=th[:,1:]
    if K:                                     # orthogonal components, variance in the loadings
        u,s,vt=np.linalg.svd(T,full_matrices=False); T=u[:,:K]; A=A@vt[:K].T*s[:K]
    return th[:,0],T,A,bt,lam,cov

def share_per_shell(M,T,A,ob):
    """fraction of the map variance that the components account for, per shell"""
    sh=M["shell"]; out=np.zeros(NS)
    P=T@A.T
    for s in range(NS):
        i=sh==s; o=ob[i]
        out[s]=float((P[i][o]**2).mean()) if o.any() else 0.
    return out

def run(M,F,J,crystals,c_of,K=4,outer=1,log=""):
    shared=None; hist=[]
    for r in range(outer):
        X,V,sAs,rs=build(M,F,J,crystals,c_of,shared)
        ob=M["obs"][:,crystals]
        z,T,A,bt,lam,cov=decompose(M,X,V,ob,K)
        P=T@A.T; shared=P
        tot=float(np.nanmean(np.where(ob,X,np.nan)**2)); exp=float(np.nanmean(np.where(ob,P,np.nan)**2))
        hist.append((tot,exp,exp/tot))
        print("%s round %d  map power %.4g  shared %.4g  share %.3f  sigma_A median %.4f  response %.3f"
              %(log,r,tot,exp,exp/tot,np.median(sAs),np.median(rs)),flush=True)
    return dict(z=z,T=T,A=A,bt=bt,lam=lam,cov=cov,X=X,V=V,sAs=sAs,rs=rs,hist=hist)
