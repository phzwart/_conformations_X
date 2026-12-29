"""Density components split per cluster, the displacement model of all 62 crystals held fixed.
Two components shared by every crystal; each cluster gets up to two of its own, and a crystal's loading on a cluster is shrunk by one minus its membership.
Clusters are grown by splitting. Components and loadings are fitted on one half of the reflections and scored on the other, and the cluster of a crystal is chosen on the fitting half, so the score is honest about both."""
import sys; sys.path.insert(0,".")
import mix; from mix import *
from mac import post
KS=2; KC=2; RG=np.random.default_rng(7)
def state(M,J,F):
    """per-crystal amplitude estimate X and its variance, at the frozen displacement model"""
    sh=M["shell"]; N=M["Zo"].shape[1]; kap=np.where(M["cen"],1.,.5); gs=F.gsc; R0=M["R0"]; X=np.zeros((len(sh),N)); Ms=np.ones_like(X)
    for k in range(N):
        off=(R0@F.c0[k]+J[k]@F.c[k].astype(np.float32))*gs; x=F.z+F.T@F.A[k]
        y,w=newton(M,M["Zo"][:,k],M["sZ"][:,k],x,F.D[sh,k],F.bt[sh,k]*F.D[sh,k]**2,off); X[:,k]=x+y; Ms[:,k]=np.maximum(1/w-kap*F.bt[sh,k],1e-6)
    return X,Ms
def emc(M,X,Ms,bt,A,lam,own,R,it=10,mask=None):
    """mac.em, with each crystal's loading on a cluster shrunk by one minus its membership; every block is centred over all 62 crystals, so a cluster's component is a contrast between its members and the rest and cannot trade off against the common structure"""
    sh=M["shell"]; ob=M["obs"] if mask is None else (M["obs"]&mask[:,None]); kap=np.where(M["cen"],1.,.5); N=X.shape[1]; K=A.shape[1]; pen=np.full((N,K),1e-9)
    for j in range(K):
        if own[j]>=0: pen[:,j]=(1-R[:,own[j]])/np.maximum(R[:,own[j]],1e-3)+1e-9
    sh0=own<0
    for _ in range(it):
        kb=kap[:,None]*bt[sh]; V=kb+Ms; th,cov,G=post(X,V,ob,A,lam[sh]); r=X-th@G.T; gc=np.einsum("nk,hkl,nl->hn",G,cov,G,optimize=True)
        Ed=(kb/V)**2*(r**2+gc)+kb*Ms/V; e=np.where(ob,Ed/kap[:,None],0)
        bt=np.maximum(np.array([(e[sh==s].sum(0)+20*e[sh==s].sum()/max(ob[sh==s].sum(),1))/(ob[sh==s].sum(0)+20) for s in range(NS)]),1e-6)
        iv=np.where(ob,1/V,0); T=th[:,1:].copy(); z=th[:,0]; A2=np.zeros_like(A)
        if sh0.any() and (~sh0).any():      # a cluster's components must be new: orthogonal to the shared block
            Qs=np.linalg.qr(T[:,sh0])[0]; T[:,~sh0]-=Qs@(Qs.T@T[:,~sh0]); th=np.c_[th[:,0],T]
        for n in range(N):
            w=iv[:,n]; S=np.einsum("h,hk,hl->kl",w,T,T)+np.einsum("h,hkl->kl",w,cov[:,1:,1:]); q=(w[:,None]*(T*(X[:,n]-z)[:,None]-cov[:,1:,0])).sum(0)
            A2[n]=np.linalg.solve(S+np.diag(pen[n]*np.trace(S)/K)+1e-9*np.eye(K),q)
        A2-=A2.mean(0); s=np.sqrt(np.maximum((A2**2).mean(0),1e-12)); A=A2/s; T=T*s
        lam=np.array([np.maximum((T[sh==q]**2+np.diagonal(cov,axis1=1,axis2=2)[sh==q][:,1:]*s**2).mean(0),1e-9) for q in range(NS)])
    V=kap[:,None]*bt[sh]+Ms; th,cov,_=post(X,V,ob,A,lam[sh])
    if sh0.any() and (~sh0).any():
        T=th[:,1:].copy(); Qs=np.linalg.qr(T[:,sh0])[0]; T[:,~sh0]-=Qs@(Qs.T@T[:,~sh0]); th=np.c_[th[:,0],T]
    return th,cov,bt,A,lam
def score(M,X,Ms,bt,th,own,G,half,btr=None):
    """per crystal and cluster: loadings from the half the components were fitted on, likelihood per reflection on each half"""
    sh=M["shell"]; ob=M["obs"]; kap=np.where(M["cen"],1.,.5); N=X.shape[1]; z=th[:,0]; T=th[:,1:]; Lf=np.zeros((N,G)); Lt=np.zeros((N,G)); bt=bt if btr is None else btr
    for g in range(G):
        c=[j for j in range(T.shape[1]) if own[j]<0 or own[j]==g]; Tg=T[:,c]
        for n in range(N):
            w=np.where(ob[:,n],1/(kap*bt[sh,n]+Ms[:,n]),0); y=X[:,n]-z; f=(w>0)&half; t=(w>0)&(~half)
            Tf=Tg[f]; a=np.linalg.solve((Tf*w[f,None]).T@Tf+1e-9*np.eye(len(c)),(Tf*w[f,None]).T@y[f])
            Lf[n,g]=-.5*(w[f]*(y[f]-Tg[f]@a)**2).sum()/max(f.sum(),1); Lt[n,g]=-.5*(w[t]*(y[t]-Tg[t]@a)**2).sum()/max(t.sum(),1)
    return Lf,Lt
def fitG(M,X,Ms,bt0,own,R,half,it,rounds=3,btr=None):
    """components and loadings on the fitting half only, membership re-read from that half each round"""
    N=X.shape[1]; K=len(own); A=RG.normal(size=(N,K))*.01; A[:,own<0]-=A[:,own<0].mean(0); lam=np.full((NS,K),1e-3); G=R.shape[1]
    th,cov,bt,A,lam=emc(M,X,Ms,bt0.copy(),A,lam,own,R,it,half)
    for _ in range(rounds if G>1 else 0):
        Lf,_=score(M,X,Ms,bt,th,own,G,half,btr); nf=np.array([((M["obs"][:,n])&half).sum() for n in range(N)])[:,None]
        E=Lf*nf; E=E-E.max(1,keepdims=True); R=np.exp(E); R=np.maximum(R/R.sum(1,keepdims=True),1e-3); R/=R.sum(1,keepdims=True)
        th,cov,bt,A,lam=emc(M,X,Ms,bt0.copy(),A,lam,own,R,it,half)
    Lf,Lt=score(M,X,Ms,bt,th,own,G,half,btr); lab=Lf.argmax(1); tot=Lt[np.arange(N),lab].sum()
    return dict(own=own.copy(),A=A,th=th,cov=cov,bt=bt,lam=lam,R=R,Lf=Lf,Lt=Lt,lab=lab,score=tot,G=G)
def grow(M,X,Ms,bt0,cap=5,it=10):
    half=RG.random(X.shape[0])<.5; N=X.shape[1]
    cur=fitG(M,X,Ms,bt0,np.array([-1]*KS+[0]*KC),np.ones((N,1)),half,it); btr=cur["bt"].copy()
    cur=fitG(M,X,Ms,bt0,np.array([-1]*KS+[0]*KC),np.ones((N,1)),half,it,btr=btr); out=[cur]
    print("clusters 1 held-out %.6f"%cur["score"],flush=True)
    while cur["G"]<cap:
        th=cur["th"]; z=th[:,0]; T=th[:,1:]; own=cur["own"]; A=cur["A"]; lab=cur["lab"]; cand=None
        for g in range(cur["G"]):
            m=np.where(lab==g)[0]
            if len(m)<6: continue
            c=[j for j in range(T.shape[1]) if own[j]<0 or own[j]==g]
            w=np.where(M["obs"][:,m],1/(np.where(M["cen"],1.,.5)[:,None]*cur["bt"][M["shell"]][:,m]+Ms[:,m]),0)
            res=(X[:,m]-z[:,None]-T[:,c]@A[np.ix_(m,c)].T)*np.sqrt(w); u,s,v=np.linalg.svd(res-res.mean(1,keepdims=True),full_matrices=False)
            if cand is None or s[0]>cand[0]: cand=(s[0],g,m,v[0])
        if cand is None: break
        _,g,m,sc=cand; Gn=cur["G"]+1; ownn=np.r_[own,[Gn-1]*KC]; Rn=np.c_[cur["R"],np.zeros(N)]
        Rn[m,g]=(sc<=0)*1.; Rn[m,Gn-1]=(sc>0)*1.; Rn=np.maximum(Rn,1e-3); Rn/=Rn.sum(1,keepdims=True)
        nw=fitG(M,X,Ms,bt0,ownn,Rn,half,it,btr=btr); print("clusters %d held-out %.6f (was %.6f) sizes %s"%(Gn,nw["score"],cur["score"],np.bincount(nw["lab"],minlength=Gn).tolist()),flush=True)
        if nw["score"]<=cur["score"]: print("  split not kept"); break
        cur=nw; out.append(cur)
    # the chosen number of clusters, refitted on every reflection
    fin=fitG(M,X,Ms,bt0,cur["own"],cur["R"],np.ones(X.shape[0],bool),it,rounds=0,btr=btr)
    return out,fin,half
if __name__=="__main__":
    t0=time.time(); M=prepmix(); M["U"]=M["U"]*0; lab,J=setup(0); F=pickle.load(open(DX/"fit62.pkl","rb"))["F"]
    X,Ms=state(M,J,F); print("state %.0fs"%(time.time()-t0),flush=True); del J
    out,fin,half=grow(M,X,Ms,F.bt); pickle.dump(dict(out=out,fin=fin,half=half,X=X,Ms=Ms),open(DX/"clusters.pkl","wb"),protocol=4)
    q=out[-1]; R=q["R"]; lb=q["lab"]; print("\nchosen: %d clusters (held-out %.6f)"%(q["G"],q["score"]))
    for g in range(q["G"]):
        k=lb==g; print("  cluster %d n=%2d | native %2d ligand %2d soaked %2d"%(g,k.sum(),(GRP[k]=="native").sum(),(GRP[k]=="ligand").sum(),(GRP[k]=="soaked").sum()))
        print("     ",[IDS_MIX[i][-4:] for i in np.where(k)[0]])
    print("\nmembership margin per crystal, log likelihood per reflection, best minus second:")
    Lf=q["Lf"]; s=np.sort(Lf,1)
    if q["G"]>1: print("  median %.2e, smallest %.2e, crystals under 1e-5: %s"%(np.median(s[:,-1]-s[:,-2]),(s[:,-1]-s[:,-2]).min(),[IDS_MIX[i][-4:] for i in np.where((s[:,-1]-s[:,-2])<1e-5)[0]]))
    print("DONE %.0fs"%(time.time()-t0))
