"""As main.py, but every crystal starts from the common model in fractional coordinates: the molecule follows the recorded cell, and the stretch measures how far it departs from that."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from mac import *
from main import FOLDS,slim,N
DD=OUT/"folds_frac"; DD.mkdir(exist_ok=True)
def fold(k):
    f=DD/("f%s.pkl"%k)
    if f.exists(): return
    try:
        t0=time.time(); M=prep(); M["U"]=M["U"]*0; FS=M["FS"]; R1=np.c_[M["R0"],M["RG"]]; R2=np.c_[R1,FS@STR.T]; te=[] if k=="all" else FOLDS[k].tolist(); tr=[i for i in range(N) if i not in te]; ker=kern(.03,4); o=dict(te=te,tr=tr,e={n:{} for n in te},a={n:{} for n in te})
        FR=fit(M,tr,0,move="rigid",outer=3); FM=fit(M,tr,0,move=True,ker=ker,outer=4,warm=FR); F3=fit(M,tr,3,move=True,ker=ker,outer=3,warm=FM); o["FM"]=slim(FM); o["FM3"]=slim(F3); print("fold",k,"fits %.0fs"%(time.time()-t0),flush=True); Lk=np.linalg.cholesky(np.exp(-D2/2/16)*SAME+1e-6*np.eye(NR))
        for n in te:
            e,a=o["e"][n],o["a"][n]
            def sc(name,F,R,K): e[name],a[name]=score(M,F,n,R,K)
            sc("B",FM,M["R0"],0); sc("rigid",FM,R1,0); sc("stretch",FM,R2,0)
            for q in (1,2,4): sc("modes%d"%q,FM,np.c_[R2,FS@modes(FM.W,q).T],0)
            V=pr(np.array([(Lk@np.random.default_rng(1000*n+j).normal(size=(NR,3))).T.ravel() for j in range(4)])); sc("random4",FM,np.c_[R2,FS@(np.linalg.qr(V.T)[0]*np.sqrt(NR))],0)
            sc("K3",F3,np.c_[R2,FS@modes(F3.W,4).T],3); sc("K3 no modes",F3,R2,3); print(IDS[n],"%.0fs"%(time.time()-t0),{q:round(v,4) for q,v in e.items()},flush=True)
        pickle.dump(o,open(f,"wb"))
    except Exception: import traceback; print("FAILED",k,traceback.format_exc()[-1200:],flush=True)
if __name__=="__main__":
    from multiprocessing import get_context
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(fold,[5,0,1,2,3,4,"all"],chunksize=1): pass
    print("DONE")
