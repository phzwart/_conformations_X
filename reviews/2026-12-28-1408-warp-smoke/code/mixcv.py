"""Is a density cluster real? Held out over crystals, which is the only honest way here: the common structure and the components are free per reflection, so a reflection the fit never saw cannot be predicted, but a crystal can.
Geometry is the one displacement model fitted over all 62 and stays fixed. For each fold the density components are fitted on the other crystals; a held-out crystal then gets its loadings from half of its own reflections under each cluster in turn, is assigned on that half, and is scored on the other half."""
import sys; sys.path.insert(0,".")
import mix; from mix import *
from mac import post
KS=2; KC=2; RG=np.random.default_rng(5)
M=prepmix(); M["U"]=M["U"]*0; SH=M["shell"]; KAP=np.where(M["cen"],1.,.5); OB=M["obs"]
F=pickle.load(open(DX/"fit62.pkl","rb"))["F"]; Q=pickle.load(open(DX/"clusters.pkl","rb")); X,Ms=Q["X"],Q["Ms"]
def emc(X_,Ms_,ob_,bt,A,lam,own,R,it=12):
    """components and loadings on the training crystals; a crystal's loading on a cluster is shrunk by one minus its membership"""
    N=X_.shape[1]; K=A.shape[1]; pen=np.full((N,K),1e-9)
    for j in range(K):
        if own[j]>=0: pen[:,j]=(1-R[:,own[j]])/np.maximum(R[:,own[j]],1e-3)+1e-9
    sh0=own<0
    for _ in range(it):
        kb=KAP[:,None]*bt[SH]; V=kb+Ms_; th,cov,G=post(X_,V,ob_,A,lam[SH]); r=X_-th@G.T
        gc=np.einsum("nk,hkl,nl->hn",G,cov,G,optimize=True); Ed=(kb/V)**2*(r**2+gc)+kb*Ms_/V; e=np.where(ob_,Ed/KAP[:,None],0)
        bt=np.maximum(np.array([(e[SH==s].sum(0)+20*e[SH==s].sum()/max(ob_[SH==s].sum(),1))/(ob_[SH==s].sum(0)+20) for s in range(NS)]),1e-6)
        T=th[:,1:].copy()
        if sh0.any() and (~sh0).any(): Qs=np.linalg.qr(T[:,sh0])[0]; T[:,~sh0]-=Qs@(Qs.T@T[:,~sh0])
        iv=np.where(ob_,1/V,0); z=th[:,0]; A2=np.zeros_like(A)
        for n in range(N):
            w=iv[:,n]; S=np.einsum("h,hk,hl->kl",w,T,T)+np.einsum("h,hkl->kl",w,cov[:,1:,1:]); q=(w[:,None]*(T*(X_[:,n]-z)[:,None]-cov[:,1:,0])).sum(0)
            A2[n]=np.linalg.solve(S+np.diag(pen[n]*np.trace(S)/K)+1e-9*np.eye(K),q)
        A2-=A2.mean(0); s=np.sqrt(np.maximum((A2**2).mean(0),1e-12)); A=A2/s; T=T*s
        lam=np.array([np.maximum((T[SH==q]**2+np.diagonal(cov,axis1=1,axis2=2)[SH==q][:,1:]*s**2).mean(0),1e-9) for q in range(NS)])
    V=KAP[:,None]*bt[SH]+Ms_; th,cov,_=post(X_,V,ob_,A,lam[SH]); T=th[:,1:].copy()
    if sh0.any() and (~sh0).any(): Qs=np.linalg.qr(T[:,sh0])[0]; T[:,~sh0]-=Qs@(Qs.T@T[:,~sh0])
    return th[:,0],T,bt
def hold(z,T,own,G,bt,n,half):
    """a crystal the components never saw: loadings from half its reflections under each cluster, scored on the other half"""
    w=np.where(OB[:,n],1/(KAP*bt[SH]+Ms[:,n]),0); y=X[:,n]-z; f=(w>0)&half; t=(w>0)&(~half); Lf=np.zeros(G); Lt=np.zeros(G)
    for g in range(G):
        c=[j for j in range(T.shape[1]) if own[j]<0 or own[j]==g]; Tg=T[:,c]; Tf=Tg[f]
        a=np.linalg.solve((Tf*w[f,None]).T@Tf+1e-9*np.eye(len(c)),(Tf*w[f,None]).T@y[f])
        Lf[g]=-.5*(w[f]*(y[f]-Tg[f]@a)**2).sum()/f.sum(); Lt[g]=-.5*(w[t]*(y[t]-Tg[t]@a)**2).sum()/t.sum()
    return Lf,Lt
FOLD=np.array_split(np.random.default_rng(0).permutation(62),6); HALF=RG.random(X.shape[0])<.5
def cv(name,lab2,G):
    own=np.r_[[-1]*KS,sum([[g]*KC for g in range(G)],[])] if G>0 else np.array([-1]*KS)
    tot=0.; pick=np.zeros(62,int); per=np.zeros(62)
    for te in FOLD:
        tr=np.array([i for i in range(62) if i not in te]); R=np.zeros((len(tr),max(G,1)))+1e-3
        for g in range(max(G,1)): R[lab2[tr]==g,g]=1.
        R/=R.sum(1,keepdims=True); A=RG.normal(size=(len(tr),len(own)))*.01; A-=A.mean(0); lam=np.full((NS,len(own)),1e-3)
        z,T,bt=emc(X[:,tr],Ms[:,tr],OB[:,tr],F.bt[:,tr].copy(),A,lam,own,R)
        btm=np.median(bt,1)
        for n in te:
            Lf,Lt=hold(z,T,own,max(G,1),btm,n,HALF); pick[n]=int(Lf.argmax()); per[n]=Lt[Lf.argmax()]; tot+=per[n]
    right=float((pick==lab2).mean()) if G>1 else np.nan
    print("%-28s G=%d held-out over crystals %.4f | crystals put in their own group %.2f"%(name,max(G,1),tot,right),flush=True)
    return tot,pick,per
if __name__=="__main__":
    t0=time.time(); base,_,pb=cv("one cluster",np.zeros(62,int),1)
    cc=np.array([np.load(OUT/"stage1"/(d+".npz"))["cell"][2] for d in IDS_MIX])
    for nm,lb in (("ligand against the rest",(GRP=="ligand").astype(int)),("native, ligand, soaked",np.array([{"native":0,"ligand":1,"soaked":2}[g] for g in GRP])),("short cell against long",(cc<39.4).astype(int))):
        t,pk,pr=cv(nm,lb,int(lb.max())+1); print("     gain over one cluster, per group:",{g:round(float((pr-pb)[lb==g].sum()),2) for g in range(int(lb.max())+1)},flush=True)
    r=[]
    for i in range(6):
        lb=np.zeros(62,int); lb[RG.choice(62,8,replace=False)]=1; r.append(cv("random 8 against the rest",lb,2)[0])
    print("\nrandom splits of the same size: %.4f to %.4f, one cluster %.4f"%(min(r),max(r),base))
    print("DONE %.0fs"%(time.time()-t0))
