"""Mutants on the wild-type model. Same path for a left-out wild type and for the mutants: wild-type mean, frame, strain, warp modes and components come from wild-type crystals only.
Step 1: gain of each layer on unseen reflections and position on the warp modes. Step 2: what is left, read in local windows for one crystal against the wild-type mean, half against half."""
import os; os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ijoint import *
from imut import mutmat
def crystal(M,U,who): 
    n=(WT6+MUT).index(who)
    if n<6: return M["Zo"][:,n],M["sZ"][:,n],M["obs"][:,n],U[:,n]
    Z,s,ob=mutmat(M,who); return Z,s,ob&(U[:,n]!=0),U[:,n]
def layer(a):
    tr,who,tag=a; f=OUT/"joint"/("mut_%s_%s_%s.pkl"%("".join(map(str,tr)),who,tag))
    if f.exists(): return
    try:
        M=prep(); R,U=nuis(M); FS=shifts(M); o=pickle.load(open(path("fr",tr,tag),"rb")); F=FitBox(o["F"]); K=F.T.shape[1]; Phi=o["Phi"]; Q=len(Phi); R2=np.c_[R,np.asarray(FS)@STR.T]; R2=np.c_[R2,np.asarray(FS)@Phi.T] if Q else R2
        Z,s,ob,u=crystal(M,U,who); half=np.random.default_rng(8).random(len(Z))<.5; r=[score(F,Z,s,ob,M,R2,u,x,y,K) for x,y in((half,~half),(~half,half))]
        # leftover: deviation from everything the wild-type model can say, each half with the other half's parameters unused (own half fits its own nuisances)
        lo=[]
        for q in r:
            D_,b=q[3][M["shell"]],q[4][M["shell"]]; off=(u+R2@q[2])*F.gsc; x=F.theta()@np.r_[1,q[1]]; ce=L.Cells(np.arange(len(x)),np.zeros(len(x),int),Z,np.maximum(s,1e-6),M["cen"],M["shell"],np.array([0]),np.arange(len(x)),np.array([0]),1,1); _,g,h=L.cell_loglik(x,(D_,b,off.real,off.imag),ce,derivs=2); w=np.maximum(-h,1e-3); w=1/(1/w+F.cov[:,0,0]); w=np.where(ob,w,1e-6); lo.append((np.where(ob,np.clip(g/np.maximum(-h,1e-3),-3,3),0).astype(np.float32),w.astype(np.float32)))
        pickle.dump(dict(ev=[q[0] for q in r],a=[q[1] for q in r],c=[q[2] for q in r],lo=lo,ob=ob,n=int(ob.sum())),open(f,"wb")); print(who,tr,tag,"%.4f"%np.mean([q[0] for q in r]),"warp",np.round(1000*np.mean([q[2][-Q:] for q in r],0),1).tolist() if Q else "","a",np.round(np.mean([q[1] for q in r],0),2).tolist(),flush=True)
    except Exception: import traceback; print("FAILED",a,traceback.format_exc()[-600:],flush=True)
if __name__=="__main__":
    full=tuple(range(6)); J=[]
    for tag in sys.argv[1:]:
        for n in full:
            tr=tuple(x for x in full if x!=n); J+=[(tr,w,tag) for w in(WT6[n],*MUT)]
    from multiprocessing import get_context
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(layer,J,chunksize=1): pass
    print("DONE")
