"""Series fit with crystal errors estimated by marginal likelihood: the common structure and the density components are integrated out, so the common structure cannot lean on one crystal.
Per crystal: scale per shell, B, rigid motion, uniform strain, smooth field; shared: common structure z, density components T (loadings A, variance per shell). All steps are Newton steps on the intensity likelihood."""
import os; os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ijoint3 import *
import torch as tt
tt.set_num_threads(1)
def newton(M,Z,s,x,D_,b,off):
    sh=M["shell"]; ce=L.Cells(np.arange(len(sh)),np.zeros(len(sh),int),Z,np.maximum(s,1e-6),M["cen"],sh,np.array([0]),np.arange(len(sh)),np.array([0]),1,1); _,g,h=L.cell_loglik(x,(D_,b,off.real,off.imag),ce,derivs=2); w=np.maximum(-h,1e-3); return np.clip(g/w,-3,3),w
def marginal(X,Ms,kap,sh,K,lb,A,ll,steps=60):
    """X: per-crystal estimates of the amplitude (h,N); Ms: their measurement variance; error variance kap*beta. Flat prior on the common value, components N(0,lambda_shell)."""
    N=X.shape[1]; x=tt.tensor(X); m=tt.tensor(Ms); k=tt.tensor(kap)[:,None]; q=tt.tensor(sh); P={"lb":tt.tensor(lb,requires_grad=True)}
    if K: P["A"]=tt.tensor(A,requires_grad=True); P["ll"]=tt.tensor(ll,requires_grad=True)
    one=tt.ones(N,1,dtype=tt.float64); C=tt.linalg.qr(tt.cat([one,tt.eye(N,dtype=tt.float64)[:,:N-1]],1))[0][:,1:]
    def nll():
        v=k*tt.exp(P["lb"][q])+m; S=tt.diag_embed(v)
        if K: a=P["A"]-P["A"].mean(0); S=S+tt.exp(P["ll"][q])[:,None,None]*(a@a.T)
        Sc=C.T@S@C; r=(x@C)[:,:,None]; ch=tt.linalg.cholesky(Sc); u=tt.linalg.solve_triangular(ch,r,upper=False); f=.5*(u**2).sum()+tt.log(tt.diagonal(ch,dim1=1,dim2=2)).sum()
        L0=P["lb"]; f=f+((L0-L0.mean(1,keepdim=True)-L0.mean(0,keepdim=True)+L0.mean())**2).sum()/2+(L0-L0.mean()).pow(2).sum()/8
        if K: f=f+(P["A"]**2).sum()*0+((P["A"]**2).sum(0)-1).pow(2).sum()*1e3
        return f
    op=tt.optim.LBFGS(list(P.values()),max_iter=steps,line_search_fn="strong_wolfe")
    def cl(): op.zero_grad(); f=nll()/len(X); f.backward(); return f
    op.step(cl); o={a:b.detach().numpy().copy() for a,b in P.items()}
    if K: o["A"]=o["A"]-o["A"].mean(0)
    return o,float(nll().detach())
def post(X,V,A,lam,z0,vz):
    """posterior mean and covariance of (common value, components) per reflection"""
    K=A.shape[1] if A is not None else 0; G=np.c_[np.ones(X.shape[1]),A] if K else np.ones((X.shape[1],1)); Pm=np.einsum("nk,hn,nl->hkl",G,1/V,G); Pm[:,0,0]+=1e-2
    if K: Pm[:,range(1,K+1),range(1,K+1)]+=1/lam[:,None]
    b=np.einsum("nk,hn,hn->hk",G,1/V,X); b[:,0]+=1e-2*z0; cov=np.linalg.inv(Pm); return np.einsum("hkl,hl->hk",cov,b),cov
def fit(M,R0,U,FS,Z,tr,K,lab="fr",outer=5,use_modes=True,verbose=False):
    sh=M["shell"]; N=len(tr); R1=np.c_[R0,FS@STR.T]; nR=R1.shape[1]; o=pickle.load(open(path(lab,tr,"base"),"rb")); F=FitBox(o["F"]); z=F.z.copy(); D=F.D.copy(); c=F.c.copy(); W=o["W"].copy(); be=np.repeat(np.maximum(F.beta.mean(1),1e-3)[:,None],N,1); kap=np.where(M["cen"],1.,.5); T=np.zeros((len(sh),0)); A=np.zeros((N,0)); lb=np.log(be); rg=np.random.default_rng(1); A_=np.linalg.qr(rg.normal(size=(N,max(K,1))))[0][:,:K]; ll=np.full(10,-6.); z0=F.z.copy()
    for it in range(outer):
        for inner in range(2):
            X=np.zeros((len(sh),N)); V=np.zeros_like(X); Ms=np.zeros_like(X)
            for k,m in enumerate(tr):
                off=(U[:,m]+R1@c[k]+FS@W[k])*F.gsc; x=z+T@A[k] if K and T.shape[1] else z; y,w=newton(M,Z[:,m],M["sZ"][:,m],x,D[sh,k],be[sh,k],off); X[:,k]=x+y; Ms[:,k]=np.maximum(1/w-kap*be[sh,k]/D[sh,k]**2,1e-6)
            q,f=marginal(X,Ms,kap,sh,K,lb,A_,ll); lb=q["lb"]; be=np.exp(lb)*D**2
            if K: A_=q["A"]; ll=q["ll"]; A=A_
            V=kap[:,None]*np.exp(lb)[sh]+Ms; th,cov=post(X,V,A if K else None,np.exp(ll)[sh] if K else None,z0,None); z=th[:,0]; T=th[:,1:]
        Fb=FitBox(dict(F.__dict__)); Fb.z=z; Fb.T=T; Fb.A=A; Fb.beta=be; Fb.D=D; Fb.c=c; Fb.cov=cov; W=fields(M,R1,U,Z,Fb,tr,FS,nR); W=W-W.mean(0)
        dc=np.zeros_like(c); dD=np.zeros_like(D)
        for k,m in enumerate(tr):
            off=(U[:,m]+R1@c[k]+FS@W[k])*F.gsc; x=z+T@A[k] if K else z; y,w=newton(M,Z[:,m],M["sZ"][:,m],x,D[sh,k],be[sh,k],off); X0=np.zeros((len(sh),10)); X0[np.arange(len(sh)),sh]=z; B=np.c_[X0,R1.real*F.gsc[:,None]]; s=w[:,None]*B; G=B.T@s; b=np.linalg.solve(G+1e-7*np.eye(len(G))*np.trace(G)/len(G),s.T@y); dD[:,k]=b[:10]; dc[k]=b[10:]
        c=c+dc-dc.mean(0); dD-=dD.mean(1,keepdims=True); D=D*(1+np.clip(dD,-.1,.1)); be=np.exp(lb)*D**2
        if verbose: print(tr,"K",K,"round",it,"objective %.1f"%f,"max dc %.4f"%abs(dc-dc.mean(0)).max(),flush=True)
    Fb=FitBox(dict(F.__dict__)); Fb.z=z; Fb.T=T; Fb.A=A; Fb.beta=be; Fb.D=D; Fb.c=c; Fb.cov=cov; Fb.lb=lb; Fb.obj=f; Fb.ll=ll; return Fb,W,modes(W,2),R1
if __name__=="__main__":
    M=prep(); R,U=nuis(M); FS=np.asarray(shifts(M)); t0=time.time()
    for K in(0,1,2):
        F,W,P,_=fit(M,R,U,FS,M["Zo"],(1,2,3,4,5),K,verbose=True); print("K",K,"%.0fs"%(time.time()-t0),"error variance per crystal (mean over shells)",np.exp(F.lb).mean(0).round(4).tolist(),"smallest",np.exp(F.lb).min().round(5),"A",np.round(F.A.T,2).tolist(),"lambda",np.exp(F.ll).round(4).tolist() if K else "",flush=True)
