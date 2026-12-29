"""Strictly low-rank warp. Mac1, 34 crystals, 2.5 A, common cell. Sobol points at 2.5 per smoothing length (20, 14, 10 A); leading directions of each level, orthogonal to rigid motion, stretch and the coarser levels.
warp of crystal n = sum over KW shared fields of (one number per crystal) x (field). The fields carry a Gaussian prior with one variance per level; numbers and stretch are integrated out per crystal (Laplace), the fields are updated with their uncertainty."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import iw
from iw import *
from scipy.spatial import cKDTree
DD=OUT/"lr"; DD.mkdir(exist_ok=True); KW=int(os.environ.get("KW","4")); PER=2.5; CUT=.2
NLEV=len(LEN)
def fields(draw):
    f=DD/("B%d.npz"%draw)
    if f.exists(): z=np.load(f,allow_pickle=True); return z["B"],[tuple(x) for x in z["lab"].tolist()]
    out=[];lab=[]
    for c in (0,1):
        i=np.where(AC==c)[0]; x=XA[i]; x=x-x.mean(0); n=len(i); T=cKDTree(x); lo,hi=x.min(0)-3,x.max(0)+3; s=qmc.scale(qmc.Sobol(3,seed=100*draw+c).random_base2(13),lo,hi); ins=T.query(s)[0]<3.; V=np.prod(hi-lo)*ins.mean(); s=s[ins]
        rig=[np.tile(e,(n,1)).ravel() for e in np.eye(3)]+[np.cross(e,x).ravel() for e in np.eye(3)]; st=[]
        for a,b in ((0,0),(1,1),(2,2),(0,1),(0,2),(1,2)): E=np.zeros((3,3)); E[a,b]=E[b,a]=1; st.append((x@E).ravel())
        Q=np.linalg.qr(np.array(rig+st).T)[0]; cols=[Q*np.sqrt(n)]; labs=[("rigid",c)]*6+[("stretch",c)]*6; used=0
        for l,r in enumerate(LEN):
            P=int(np.ceil(V/(r/PER)**3)); g=s[used:used+P]; used+=P; k=lambda a,b:np.exp(-((a[:,None]-b[None])**2).sum(-1)/2/r**2); w,U=np.linalg.eigh(k(g,g)); q=w>1e-8*w[-1]; X=np.kron(k(x,g)@U[:,q]/np.sqrt(w[q]),np.eye(3)); X=X-Q@(Q.T@X); X=X-Q@(Q.T@X); u,sv,_=np.linalg.svd(X,full_matrices=False); kp=sv>CUT*sv[0]; u,sv=u[:,kp],sv[kp]; Q=np.c_[Q,u]; cols.append(u*sv*np.sqrt(n/(sv**2).sum())); labs+=[("level%d"%l,c)]*int(kp.sum())
        B=np.concatenate(cols,1); full=np.zeros((NA*3,B.shape[1]),np.float32); full[(i[:,None]*3+np.arange(3)).ravel()]=B; out.append(full); lab+=labs
    B=np.concatenate(out,1); np.savez(f,B=B,lab=np.array(lab,object)); return B,lab
iw.fields=fields; iw.DD=DD
def jacw(a): return iw.jac(a)
def fit3(M,J,lab,tr,outer=16,log=None):
    Z=M["Zo"]; sh=M["shell"]; N=len(tr); ob=M["obs"][:,tr]; kap=np.where(M["cen"],1.,.5); n=len(sh); XX=lam_xx(M); R0=M["R0"]; nr=R0.shape[1]; rg=np.array([l[0]=="rigid" for l in lab]); st=np.array([l[0]=="stretch" for l in lab]); fx=np.where(rg|st)[0]; wi=np.where(~(rg|st))[0]; lev=np.array([int(lab[i][0][-1]) for i in wi]); isr=rg[fx]; p=len(wi); nf=len(fx)
    vs=np.full((~isr).sum(),.01**2); s2=np.full(NLEV,.005**2); V=None; al=np.zeros((N,KW)); z=M["ec"].copy(); g=np.ones(NS); D=np.ones((NS,N)); bt=np.full((NS,N),.03); c0=np.zeros((N,nr)); c=np.zeros((N,len(lab))); A=np.zeros((N,KD)); lam=np.full((NS,KD),1e-3); T=np.zeros((n,KD)); cov=np.zeros((n,1+KD,1+KD)); vP=np.zeros((n,N),np.float32); Jm=sum(J[m] for m in tr)/N; hist=[]
    for it in range(outer):
        gs=g[sh]; OF=np.zeros((n,N),complex)
        for k,m in enumerate(tr): OF[:,k]=(R0@c0[k]+J[m]@c[k].astype(np.float32))*gs
        for inner in range(3 if it==0 else 1):
            X=np.zeros((n,N)); Ms=np.ones_like(X)
            for k,m in enumerate(tr): x=z+T@A[k]; b=bt[sh,k]*D[sh,k]**2; y,w=newton(M,Z[:,m],M["sZ"][:,m],x,D[sh,k],b,OF[:,k]); X[:,k]=x+y; Ms[:,k]=np.maximum(1/w-kap*bt[sh,k],1e-6)+vP[:,k]
            if it==0 and inner==0: r=np.where(ob,X-z[:,None],0); r=r-r.mean(1,keepdims=True); l,v=np.linalg.eigh(r.T@r); A=v[:,::-1][:,:KD]*np.sqrt(N); A=A-A.mean(0)
            th,cov,bt,A,lam=em(X,Ms,ob,kap,sh,bt,A,lam,12); z=th[:,0]; T=th[:,1:]; wb=(ob/(Ms+kap[:,None]*bt[sh])).mean(1); Bq=(np.c_[Jm,R0.real].astype(float))*gs[:,None]; G=Bq.T@(wb[:,None]*Bq); T=T-Bq@np.linalg.solve(G+1e-6*np.diag(np.diag(G)),Bq.T@(wb[:,None]*T))
        g=np.array([(z[sh==s]*M["ec"][sh==s]).sum()/(M["ec"][sh==s]**2).sum() for s in range(NS)]); gs=g[sh]; HH=[];hh=[]; aux=[]
        for k,m in enumerate(tr):
            o=ob[:,k]; Jg=J[m]*gs[:,None].astype(np.float32); y,w=newton(M,Z[:,m],M["sZ"][:,m],z+T@A[k],D[sh,k],bt[sh,k]*D[sh,k]**2,(R0@c0[k]+J[m]@c[k].astype(np.float32))*gs); w=np.where(o,1/(1/w+cov[:,0,0]),0); Nu=np.c_[XX*(z+T@A[k])[:,None],R0.real*gs[:,None],T]; sw=np.sqrt(w).astype(np.float32); Bj=Jg*sw[:,None]; Bn=Nu*sw[:,None]; Gn=Bn.T@Bn+np.diag(np.r_[np.full(NS+nr,1e-6),np.ones(KD)]); Gc=Bn.T@Bj; ys=(y+Jg@c[k].astype(np.float32))*sw; S_=np.linalg.solve(Gn,Gc); HH.append((Bj.T@Bj).astype(float)-Gc.T@S_); hh.append((Bj.T@ys).astype(float)-S_.T@(Bn.T@ys)); aux.append((Gn,Gc,Bn.T@ys))
        pf=np.where(isr,1/.1**2,0.); pf[~isr]=1/vs
        if V is None:                      # first pass: one free warp per crystal, only to start the shared fields
            pd=np.zeros(len(lab)); pd[fx]=pf; pd[wi]=1/s2[lev]; W=np.array([np.linalg.solve(H+np.diag(pd),h)[wi] for H,h in zip(HH,hh)]); W-=W.mean(0); u,s,v=np.linalg.svd(W,full_matrices=False); V=v[:KW].T*s[:KW]/np.sqrt(N); s2=np.array([max((V[lev==l]**2).mean(),1e-9) for l in range(NLEV)])
        for sub in range(6):               # numbers per crystal, then fields
            E1=np.zeros((N,nf+KW)); E2=np.zeros((N,nf+KW,nf+KW)); Pq=np.zeros((len(lab),nf+KW)); Pq[fx,np.arange(nf)]=1; Pq[wi,nf:]=V; Cv=[]
            for k in range(N): Hr=Pq.T@HH[k]@Pq+np.diag(np.r_[pf,np.ones(KW)]); Cc=np.linalg.inv(Hr); E1[k]=Cc@(Pq.T@hh[k]); E2[k]=Cc; Cv.append(Cc)
            E1-=E1.mean(0); E2=E2+np.einsum("ni,nj->nij",E1,E1); vs=np.maximum(np.diagonal(E2.mean(0))[:nf][~isr],1e-9); pf[~isr]=1/vs; big=np.zeros((p*KW,p*KW)); rhs=np.zeros((p,KW))
            for k in range(N): Hw=HH[k][np.ix_(wi,wi)]; Aa=E2[k][nf:,nf:]; big+=np.kron(Aa,Hw); rhs+=np.outer(hh[k][wi],E1[k][nf:])-HH[k][np.ix_(wi,fx)]@E2[k][:nf,nf:]
            Iv=np.linalg.inv(big+np.diag(np.tile(1/s2[lev],KW))); V=(Iv@rhs.T.ravel()).reshape(KW,p).T; vv=np.diag(Iv).reshape(KW,p).T; s2=np.array([max((V[lev==l]**2+vv[lev==l]).mean(),1e-10) for l in range(NLEV)])
            Ca=E2[:,nf:,nf:].mean(0); L_=np.linalg.cholesky(Ca); V=V@L_; al=np.linalg.solve(L_,E1[:,nf:].T).T; u,s,v=np.linalg.svd(V,full_matrices=False); V=u*s; al=al@v.T
        Pq[wi,nf:]=V
        for k,m in enumerate(tr): Hr=Pq.T@HH[k]@Pq+np.diag(np.r_[pf,np.ones(KW)]); Cc=np.linalg.inv(Hr); e=Cc@(Pq.T@hh[k]); E1[k]=e; Cv[k]=Cc
        E1-=E1.mean(0); al=E1[:,nf:]; c=E1@Pq.T; dD=np.zeros_like(D); c0n=np.zeros_like(c0)
        for k,m in enumerate(tr): Gn,Gc,bn=aux[k]; e=np.linalg.solve(Gn,bn-Gc@c[k]); dD[:,k]=e[:NS]; c0n[k]=e[NS:NS+nr]; Jr=(J[m]@Pq.astype(np.float32))*gs[:,None].astype(np.float32); vP[:,k]=np.einsum("hi,ij,hj->h",Jr,Cv[k],Jr)
        c0=c0+c0n-c0n.mean(0); dD-=dD.mean(1,keepdims=True); D=D*(1+np.clip(dD,-.1,.1)); size=np.sqrt((V**2).sum(0)); hist.append(size); sha=[(al[:,j]**2).mean() for j in range(KW)]
        if log and (it%5==4 or it==outer-1): print(log,"round",it,"stretch %.4f"%np.sqrt(vs.mean()),"level sd",np.sqrt(s2).round(5).tolist(),"field size",size.round(5).tolist(),"resolved share",np.round(sha,2).tolist(),"density %.2e"%lam.sum(1).mean(),flush=True)
    return Box(z=z,T=T,A=A,D=D,bt=bt,c=c,c0=c0,g=g,lam=lam,cov=cov,gsc=g[sh],tr=list(tr),V=V,al=al,vs=vs,s2=s2,wi=wi,fx=fx,isr=isr,lev=lev,hist=hist)
def layers3(M,F,n,Jn):
    e={}; f=F.fx; R=f[F.isr]; S=f[~F.isr]; rg=np.random.default_rng(1000+n); Vr=rg.normal(size=F.V.shape)*np.sqrt(F.s2[F.lev])[:,None]; Vr*=np.sqrt((F.V**2).sum(0)/(Vr**2).sum(0)); W=Jn[:,F.wi]; U0=np.zeros(len(Jn),complex)
    def sc(name,k,K,V=F.V,st=True,rig=True):
        cols=[];v=[]
        if rig: cols.append(Jn[:,R]); v+=[.1**2]*len(R)
        if st: cols.append(Jn[:,S]); v+=F.vs.tolist()
        if k: cols.append(W@V[:,:k].astype(np.float32)); v+=[1.]*k
        X=np.concatenate(cols,1).astype(np.float32) if cols else np.zeros((len(Jn),1),np.float32); e[name],q=score2(M,F,n,X,np.diag(v) if cols else np.zeros((1,1)),K,U0); return q
    sc("scale and B",0,0,st=False,rig=False); sc("rigid",0,0,st=False); sc("stretch",0,0)
    for k in range(1,KW+1): sc("warp %d"%k,k,0)
    sc("random %d"%KW,KW,0,V=Vr); sc("random 2",2,0,V=Vr); sc("density, warp %d"%KW,KW,KD); sc("density, warp 2",2,KD); sc("density, no warp",0,KD); sc("density alone",0,KD,st=False,rig=False); return e
def run3(job):
    d,k=job; f=DD/("k%d_d%d_%s.pkl"%(KW,d,k))
    if f.exists(): return
    try:
        t0=time.time(); M=prep(); M["U"]=M["U"]*0; lab=fields(d)[1]; J={n:np.load(DD/("J%d_%02d.npy"%(d,n)),mmap_mode="r") for n in range(N)}; te=[] if k=="all" else FOLDS[k].tolist(); tr=[i for i in range(N) if i not in te]; F=fit3(M,J,lab,tr,log="draw %d fold %s"%(d,k)); print("draw",d,"fold",k,"fit %.0fs"%(time.time()-t0),flush=True); E={}
        for n in te: E[n]=layers3(M,F,n,np.asarray(J[n])); print(IDS[n],"%.0fs"%(time.time()-t0),{a:round(v,4) for a,v in E[n].items()},flush=True)
        pickle.dump(dict(F=F,E=E,te=te,tr=tr,lab=lab),open(f,"wb"))
    except Exception: import traceback; print("FAILED",job,traceback.format_exc()[-1500:],flush=True)
if __name__=="__main__":
    from multiprocessing import get_context
    from collections import Counter
    t0=time.time(); dr=[0,1]
    for d in dr: lab=fields(d)[1]; print("draw",d,"columns",len(lab),dict(Counter(l[0]+" "+"AB"[int(l[1])] for l in lab)),"%.0fs"%(time.time()-t0),flush=True)
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(jacw,[(n,dr) for n in range(N)],chunksize=1): pass
    print("derivatives done %.0fs"%(time.time()-t0),flush=True); jobs=[(0,"all"),(1,"all")]+[(0,k) for k in range(6)]+[(1,k) for k in range(6)]
    if len(sys.argv)>1: jobs=jobs[:int(sys.argv[1])]
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(run3,jobs,chunksize=1): pass
    print("DONE %.0fs"%(time.time()-t0))
