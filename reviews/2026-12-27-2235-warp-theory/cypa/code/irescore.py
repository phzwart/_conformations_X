"""Score the saved coupled components on the left-out crystal (columns scaled so that a coefficient of one is reachable); two density-and-movement controls: components with the crystals' coefficients shuffled in space are not possible at n=5, so random smooth fields of the same size serve for movement."""
import os; os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ijoint import *
def one(n):
    M=prep(); R,U=nuis(M); FS=np.asarray(shifts(M)); tr=tuple(x for x in range(6) if x!=n); F=FitBox(pickle.load(open(path("fr",tr,"base"),"rb"))["F"]); half=np.random.default_rng(8).random(len(F.z))<.5; R1=np.c_[R,FS@STR.T]; C=pickle.load(open(OUT/("couple_fr_%d.pkl"%n),"rb")); s=100.
    sc=lambda X:[score(F,M["Zo"][:,n],M["sZ"][:,n],M["obs"][:,n],M,np.c_[R1,X*s] if X is not None else R1,U[:,n],x,y,0,120) for x,y in((half,~half),(~half,half))]
    o={"strain":(np.mean([q[0] for q in sc(None)]),None)}
    for k,v in C.items():
        if k=="strain" or k[1]!=2: continue
        K=k[1]; X=FS@v["Ph"].T+v["T"]/F.gsc[:,None]; q=sc(X); o[k]=(np.mean([x[0] for x in q]),[(x[2][-K:]*s).round(3).tolist() for x in q])
    for K in(2,):
        v=C["both",K]; q=sc(np.c_[FS@v["Ph"].T,v["T"]/F.gsc[:,None]]); o["separate",K]=(np.mean([x[0] for x in q]),[(x[2][-2*K:]*s).round(3).tolist() for x in q])
    print(WT6[n],{str(k):round(v[0]-o["strain"][0],4) for k,v in o.items()},o["both",2][1],o["separate",2][1],flush=True); return n,o
if __name__=="__main__":
    from multiprocessing import get_context
    with get_context("spawn").Pool(2) as p: r=dict(p.imap(one,range(6)))
    pickle.dump(r,open(OUT/"couple_scores.pkl","wb"))
    for k in r[0]: d=[r[n][k][0]-r[n]["strain"][0] for n in range(6)]; print(k,np.round(d,4).tolist(),"mean %.4f"%np.mean(d))
