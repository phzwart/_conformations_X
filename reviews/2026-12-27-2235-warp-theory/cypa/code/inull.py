"""Six simulated crystals with one common structure, their own motion, strain, B, scale and noise, and NO shared density change. Same fits as the real series."""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ijoint3 import *
def make(k):
    f=OUT/("null%d_Z.pkl"%k)
    if f.exists(): return
    M=prep(); R,U=nuis(M); FS=np.asarray(shifts(M)); R1=np.c_[R,FS@STR.T]; o=pickle.load(open(path("fr",tuple(range(6)),"base"),"rb")); F=FitBox(o["F"]); sh=M["shell"]; rg=np.random.default_rng(900+k); Z=M["Zo"].copy()
    for n in range(6):
        off=(U[:,n]+R1@F.c[n]+FS@o["W"][n])*F.gsc; b=F.beta[sh,n]; m=len(sh); e=np.where(M["cen"],rg.normal(size=m),(rg.normal(size=m)+1j*rg.normal(size=m))/np.sqrt(2)); x=F.z+off; x=np.where(M["cen"],x.real,x); E=F.D[sh,n]*x+np.sqrt(b)*e; Z[:,n]=abs(E)**2+M["sZ"][:,n]*rg.normal(size=m)
    print("null",k,"corr with real",np.round([np.corrcoef(Z[:,n],M["Zo"][:,n])[0,1] for n in range(6)],3),flush=True); pickle.dump(dict(Z=Z),open(f,"wb"))
if __name__=="__main__":
    make(0); full=tuple(range(6)); J=[("null0",tuple(x for x in full if x!=o),(o,),0,K,0) for o in full for K in(0,3)]
    from multiprocessing import get_context
    # base files first, one per training set
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(jobj,[j for j in J if j[4]==0],chunksize=1): pass
        for _ in p.imap(jobj,[j for j in J if j[4]==3],chunksize=1): pass
    print("DONE")
