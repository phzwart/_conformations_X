"""Like for like: mean, noise and scale of the five training crystals held fixed; only the per-crystal columns offered to the left-out crystal change. Also Q0_K0 refined for the same number of rounds as the others."""
import os; os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ijoint import *
def one(n):
    M=prep(); R,U=nuis(M); FS=np.asarray(shifts(M)); tr=tuple(x for x in range(6) if x!=n); o=pickle.load(open(path("fr",tr,"base"),"rb")); F=FitBox(o["F"]); half=np.random.default_rng(8).random(len(F.z))<.5; Lk=np.linalg.cholesky(KG+1e-6*np.eye(NR)); R1=np.c_[R,FS@STR.T]
    sc=lambda R_,F_=F:[score(F_,M["Zo"][:,n],M["sZ"][:,n],M["obs"][:,n],M,R_,U[:,n],x,y,0) for x,y in((half,~half),(~half,half))]
    e=lambda r:float(np.mean([q[0] for q in r])); out={"rigid":e(sc(R)),"strain":e(sc(R1))}
    for Q in(1,2,3): r=sc(np.c_[R1,FS@modes(o["W"],Q).T]); out["warp%d"%Q]=e(r); out["coef%d"%Q]=[(1000*q[2][-Q:]).round(1).tolist() for q in r]
    for k in range(4):
        rg=np.random.default_rng(50*n+k); V=pr(np.array([(Lk@rg.normal(size=(NR,3))).T.ravel() for _ in range(2)])); out["rand%d"%k]=e(sc(np.c_[R1,FS@(np.linalg.qr(V.T)[0]*np.sqrt(NR))]))
    F2=fitj(M,M["Zo"],tr,0,R1,U,init=dict(z=F.z,D=F.D,be=F.beta,g=F.g,c=F.c)); out["strain_more_rounds"]=e(sc(R1,F2)); print(WT6[n],{k:(round(v,4) if isinstance(v,float) else v) for k,v in out.items()},flush=True); return n,out
if __name__=="__main__":
    from multiprocessing import get_context
    with get_context("spawn").Pool(2) as p: r=dict(p.imap(one,range(6)))
    pickle.dump(r,open(OUT/"frozen.pkl","wb"))
    for k in("strain","warp1","warp2","warp3","rand0","rand1","rand2","rand3","strain_more_rounds"): d=[r[n][k]-r[n]["strain" if k!="strain" else "rigid"] for n in range(6)]; print(k,"gain over","strain" if k!="strain" else "rigid",np.round(d,4).tolist(),"mean %.4f"%np.mean(d))
