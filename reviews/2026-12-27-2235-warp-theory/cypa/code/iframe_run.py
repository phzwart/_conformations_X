import os; os.environ["OMP_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from iframe import *
if __name__=="__main__":
    (OUT/"fr").mkdir(exist_ok=True); M=prep(); R,U=nuis(M)
    # plant: 12 random side chains share one collective mode; second-state occupancy 0.30 with sd 0.11 between crystals (a 0.3 kcal/mol scatter in dG)
    f=OUT/"plant11_Z.pkl"
    if not f.exists():
        p=pickle.load(open(OUT/"plant.pkl","rb")); rng=np.random.default_rng(11); d=rng.normal(size=6); d=(d-d.mean())/d.std(ddof=1); occ=.30+.11*d; Z=M["Zo"].copy(); b=np.sqrt(np.maximum(Z,0))
        for n in range(6): Z[:,n]=M["Zo"][:,n]+np.abs(b[:,n]+occ[n]*p["u"])**2-b[:,n]**2
        pickle.dump(dict(Z=Z,occ=occ,pick=p["pick"]),open(f,"wb")); print("planted occupancies",occ.round(2).tolist(),flush=True)
    full=tuple(range(6)); lo=lambda lab,K:[(lab,tuple(x for x in full if x!=o),(o,),K) for o in full]
    J=lo("fr",0)+lo("fr",1)+lo("fr",2)+lo("plant11",1)+lo("plant11",0)+lo("fr",3)+[("fr",full,(),K) for K in(1,2)]
    from multiprocessing import get_context
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(job,J,chunksize=1): pass
    print("DONE")
