"""PPCA whose loading is movement plus density, one coefficient per crystal and component. Loading prior: smooth field (GP) + free density (variance per shell, learned).
Fitted by alternating least squares on the linearised intensity likelihood of the five training crystals; the sixth is scored with the full intensity likelihood, half of its reflections against the other half. Mean held fixed in all variants."""
import os; os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ijoint import *
def lin(M,R1,U,Z,F,cols):
    sh=M["shell"]; Y=[];W=[]
    for k,m in enumerate(cols):
        off=(U[:,m]+R1@F.c[k])*F.gsc; ce=L.Cells(np.arange(len(sh)),np.zeros(len(sh),int),Z[:,m],np.maximum(M["sZ"][:,m],1e-6),M["cen"],sh,np.array([0]),np.arange(len(sh)),np.array([0]),1,1); _,g,h=L.cell_loglik(F.z,(F.D[sh,k],F.beta[sh,k],off.real,off.imag),ce,derivs=2); w=np.maximum(-h,1e-3); y=np.clip(g/w,-3,3); Y.append(y); W.append(w)
    return np.array(Y),np.array(W)
def fitk(M,R1,FS,F,Y,W,K,warp,dens,A0_,it=25):
    sh=M["shell"]; N,H=Y.shape; Nu=np.zeros((H,10)); Nu[np.arange(H),sh]=F.z; Nu=np.c_[Nu,R1.real*F.gsc[:,None]]; Fr=np.asarray(FS.real,float)*F.gsc[:,None]; v=np.array([(w*y*y).mean() for y,w in zip(Y,W)]); W=W/v[:,None]
    PN=[]
    for n in range(N): sw=W[n][:,None]*Nu; PN.append(np.linalg.solve(Nu.T@sw+1e-6*np.eye(Nu.shape[1])*np.trace(Nu.T@sw)/Nu.shape[1],sw.T))
    clean=lambda n,x:x-Nu@(PN[n]@x); Yc=np.array([clean(n,Y[n]) for n in range(N)]); mu=(W*Yc).sum(0)/W.sum(0); Yc=Yc-mu; Fc=[clean(n,Fr) for n in range(N)] if warp else None; G=[f.T@(W[n][:,None]*f) for n,f in enumerate(Fc)] if warp else None
    A=A0_.copy(); T=np.zeros((H,K)); Ph=np.zeros((K,3*NR)); lam=np.full(10,1e-3); Ci=CW/(.01**2)*1e-4     # unit coefficient variance; field size enters through CW
    for i in range(it):
        A=A-A.mean(0); q,r=np.linalg.qr(A); A=q*np.sqrt(N)
        if warp:
            rr=[W[n]*(Yc[n]-T@A[n]) for n in range(N)]; g=np.concatenate([sum(A[n,k]*(Fc[n].T@rr[n]) for n in range(N)) for k in range(K)]); GG=np.block([[sum(A[n,k]*A[n,l]*G[n] for n in range(N)) for l in range(K)] for k in range(K)]); C=np.kron(np.eye(K),CW); Ph=(C@np.linalg.solve(GG@C+np.eye(len(g)),g)).reshape(K,-1); Ph=pr(Ph)
        if dens:
            rr=np.array([Yc[n]-(Fc[n]@(Ph.T@A[n]) if warp else 0) for n in range(N)]); Gt=np.einsum("nh,nk,nl->hkl",W,A,A); b=np.einsum("nh,nk,nh->hk",W,A,rr); iv=np.linalg.inv(Gt+np.eye(K)/lam[sh][:,None,None]); T=np.einsum("hkl,hl->hk",iv,b); lam=np.array([max(((T[sh==s]**2).sum(1)+np.trace(iv[sh==s],axis1=1,axis2=2)).mean()/K,1e-7) for s in range(10)])
        for n in range(N): X=T+(Fc[n]@Ph.T if warp else 0); A[n]=np.linalg.solve(X.T@(W[n][:,None]*X)+np.eye(K)*(1 if i else 1e-3),X.T@(W[n]*Yc[n]))
    e=np.array([[np.linalg.norm(np.sqrt(W[n])*(Fc[n]@Ph[k])) if warp else 0,np.linalg.norm(np.sqrt(W[n])*T[:,k])] for k in range(K) for n in range(N)]).reshape(K,N,2).mean(1)
    return A,Ph,T,lam,e
def one(a):
    lab,n=a; f=OUT/("couple_%s_%d.pkl"%(lab,n))
    if f.exists(): return
    try:
        M=prep(); R,U=nuis(M); FS=np.asarray(shifts(M)); Z=Zof(M,lab); tr=tuple(x for x in range(6) if x!=n); R1=np.c_[R,FS@STR.T]; b=path(lab,tr,"base")
        if not b.exists(): F=fitj(M,Z,tr,0,R1,U); Wf=fields(M,R1,U,Z,F,tr,FS,R1.shape[1]); pickle.dump(dict(F=F.__dict__,W=Wf),open(b,"wb"))
        o=pickle.load(open(b,"rb")); F=FitBox(o["F"]); half=np.random.default_rng(8).random(len(F.z))<.5; Y,W=lin(M,R1,U,Z,F,tr); sv=np.linalg.svd(o["W"]-o["W"].mean(0),full_matrices=False)[0]; out={}
        sc=lambda Rx:[score(F,Z[:,n],M["sZ"][:,n],M["obs"][:,n],M,Rx,U[:,n],x,y,0) for x,y in((half,~half),(~half,half))]
        out["strain"]=dict(ev=np.mean([q[0] for q in sc(R1)]))
        for K in(1,2,3):
            for nm,w,d in(("move",1,0),("density",0,1),("both",1,1)):
                A,Ph,T,lam,e=fitk(M,R1,FS,F,Y,W,K,w,d,sv[:,:K]); s=.03; q=sc(np.c_[R1,(FS@Ph.T+T/F.gsc[:,None])/ (1/1.)*s]); out[nm,K]=dict(ev=np.mean([x[0] for x in q]),a=[x[2][-K:]*s for x in q],A=A,Ph=Ph,T=T.astype(np.float32),lam=lam,e=e)
        pickle.dump(out,open(f,"wb")); print(lab,WT6[n],{str(k):(round(v["ev"]-out["strain"]["ev"],4)) for k,v in out.items() if k!="strain"},"coef both2",np.round(out["both",2]["a"],2).tolist(),"size move/density",out["both",2]["e"].round(1).tolist(),flush=True)
    except Exception: import traceback; print("FAILED",a,traceback.format_exc()[-800:],flush=True)
if __name__=="__main__":
    J=[(lab,n) for lab in sys.argv[1:] for n in range(6)]
    from multiprocessing import get_context
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(one,J,chunksize=1): pass
    print("DONE")
