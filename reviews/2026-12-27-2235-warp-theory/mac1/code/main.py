"""Six crystal folds (28 crystals to learn from, the rest left out). Density components with and without movement; every score is the full intensity likelihood of a left-out crystal."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from mac import *
TAU,RC=[float(x) for x in os.environ.get("MAC_KER",".03,4").split(",")]
N=len(IDS); PERM=np.random.default_rng(0).permutation(N); FOLDS=np.array_split(PERM,6); (OUT/"folds").mkdir(exist_ok=True)
slim=lambda F:Box(**{k:(v.astype(np.float32) if isinstance(v,np.ndarray) and v.ndim>1 else v) for k,v in F.__dict__.items()})
def fold(k):
    f=OUT/"folds"/("f%s.pkl"%k)
    if f.exists(): return
    try:
        t0=time.time(); M=prep(); FS=M["FS"]; R1=np.c_[M["R0"],M["RG"]]; R2=np.c_[R1,FS@STR.T]; zero=np.zeros((len(M["ec"]),0),complex); U0=np.zeros(len(M["ec"]),complex); te=[] if k=="all" else FOLDS[k].tolist(); tr=[i for i in range(N) if i not in te]; ker=kern(TAU,RC); o=dict(te=te,tr=tr,e={n:{} for n in te},a={n:{} for n in te})
        FA=fit(M,tr,0,move=False,outer=3); fa={0:FA}
        for K in (1,2,3,5): fa[K]=fit(M,tr,K,move=False,outer=3,warm=FA)
        FR=fit(M,tr,0,move="rigid",outer=3); FM=fit(M,tr,0,move=True,ker=ker,outer=4,warm=FR); fm={0:FM}
        for K in (1,3,5): fm[K]=fit(M,tr,K,move=True,ker=ker,outer=3,warm=FM)
        print("fold",k,"fits %.0fs"%(time.time()-t0),"field shares",(lambda v:(v/v.sum())[:6].round(2).tolist())(np.linalg.svd(FM.W-FM.W.mean(0),compute_uv=False)**2),flush=True)
        o["FM"]=slim(FM); o["FA3"]=slim(fa[3]); o["FM3"]=slim(fm[3]); o["lamA"]={K:fa[K].lam for K in fa}; o["lamM"]={K:fm[K].lam for K in fm}; Lk=np.linalg.cholesky(np.exp(-D2/2/RC**2)*SAME+1e-6*np.eye(NR))
        def rnd(q,seed): V=pr(np.array([(Lk@np.random.default_rng(seed+j).normal(size=(NR,3))).T.ravel() for j in range(q)])); return np.linalg.qr(V.T)[0].T*np.sqrt(NR)
        for n in te:
            e,a=o["e"][n],o["a"][n]
            def sc(name,F,R,K,**kw): e[name],a[name]=score(M,F,n,R,K,**kw)
            sc("A scale",FA,zero,0,U=U0); sc("A B",FA,M["R0"],0,U=U0)
            for K in (1,2,3,5): sc("A K%d"%K,fa[K],M["R0"],K,U=U0)
            sc("M placed",FM,M["R0"],0); sc("M rigid",FM,R1,0); sc("M stretch",FM,R2,0)
            for q in (1,2,3,4,8): sc("M modes%d"%q,FM,np.c_[R2,FS@modes(FM.W,q).T],0)
            for s in (0,1): sc("M random2 %d"%s,FM,np.c_[R2,FS@rnd(2,1000*n+10*s).T],0)
            for K in (1,3,5): sc("M modes4 K%d"%K,fm[K],np.c_[R2,FS@modes(fm[K].W,4).T],K)
            sc("M stretch K3",fm[3],R2,3); print(IDS[n],"%.0fs"%(time.time()-t0),{q:round(v,4) for q,v in e.items()},flush=True)
        pickle.dump(o,open(f,"wb"))
    except Exception: import traceback; print("FAILED",k,traceback.format_exc()[-1200:],flush=True)
if __name__=="__main__":
    from multiprocessing import get_context
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(fold,["all",0,1,2,3,4,5],chunksize=1): pass
    print("DONE")
