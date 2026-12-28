"""All layers with crystal errors from marginal likelihood; every score is the full intensity likelihood of the left-out crystal."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ireml import *
DD=OUT/"reml"; DD.mkdir(exist_ok=True); full=tuple(range(6))
def job(a):
    lab,n=a; f=DD/("%s_%s.pkl"%(lab,n))
    if f.exists(): return
    try:
        t0=time.time(); M=prep(); R,U=nuis(M); FS=np.asarray(shifts(M)); Z=Zof(M,lab); sh=M["shell"]
        if n=="full":
            o={}
            for K in(0,1,2):
                F,W,P,R1=fit(M,R,U,FS,Z,full,K,lab); o[K]=dict(z=F.z,T=F.T,A=F.A,D=F.D,c=F.c,lb=F.lb,ll=F.ll,obj=F.obj,cov=F.cov.astype(np.float32),gsc=F.gsc,W=W,Phi=modes(W,3))
            pickle.dump(o,open(f,"wb")); print(lab,"full %.0fs"%(time.time()-t0),"errors",np.exp(o[0]["lb"]).mean(0).round(4).tolist(),"K1 loadings",o[1]["A"].T.round(2).tolist(),"variance per shell",np.exp(o[1]["ll"]).round(4).tolist(),flush=True); return
        tr=tuple(x for x in full if x!=n); half=np.random.default_rng(8).random(len(sh))<.5; o=dict(e={},par={})
        def sc(name,F,Rm,K):
            v=[score(F,Z[:,n],M["sZ"][:,n],M["obs"][:,n],M,Rm,U[:,n],x,y,K) for x,y in((half,~half),(~half,half))]; o["e"][name]=float(np.mean([q[0] for q in v])); o["par"][name]=v
        F0,W,P,R1=fit(M,R,U,FS,Z,tr,0,lab); o["Phi"]=P; o["lb"]=F0.lb; o["z"]=F0.z; RP=np.c_[R1,FS@P.T]
        if lab=="fr":
            sc("none",F0,np.zeros((len(sh),1),complex),0); sc("rigid",F0,R,0); sc("stretch",F0,R1,0); sc("modes",F0,RP,0); sc("mode1",F0,np.c_[R1,FS@P[:1].T],0); Lk=np.linalg.cholesky(KG+1e-6*np.eye(NR))
            for k in range(3): rg=np.random.default_rng(50*n+k); V=pr(np.array([(Lk@rg.normal(size=(NR,3))).T.ravel() for _ in range(2)])); sc("random%d"%k,F0,np.c_[R1,FS@(np.linalg.qr(V.T)[0]*np.sqrt(NR))],0)
        else: sc("modes",F0,RP,0)
        for K in(1,2):
            F,W_,P_,_=fit(M,R,U,FS,Z,tr,K,lab); o["T%d"%K]=F.T; o["cov%d"%K]=F.cov.astype(np.float32); o["z%d"%K]=F.z; o["A%d"%K]=F.A; o["Phi%d"%K]=P_; sc("density%d"%K,F,np.c_[R1,FS@P_.T],K)
            if lab=="fr" and K==1: sc("density1_no_modes",F,R1,1)
        o["gsc"]=F0.gsc; pickle.dump(o,open(f,"wb")); print(lab,WT6[n],"%.0fs"%(time.time()-t0),{k:round(v,4) for k,v in o["e"].items()},flush=True)
    except Exception: import traceback; print("FAILED",a,traceback.format_exc()[-900:],flush=True)
if __name__=="__main__":
    from multiprocessing import get_context
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(job,[("fr","full")]+[("fr",n) for n in full]+[("null0",n) for n in full],chunksize=1): pass
    print("DONE")
