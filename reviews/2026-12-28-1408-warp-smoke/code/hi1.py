"""Beyond 2.5 A, step 1: place the common model, scale every crystal to 1.6 A, keep the reflections that the fit never saw."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from mac import *
if __name__=="__main__":
    from multiprocessing import get_context
    t0=time.time()
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(stage1,IDS,chunksize=1): pass
    M=build_matrix(IDS,NS,0.9); low=pickle.load(open(HERE/"d2.5"/"M.pkl","rb")); seen={tuple(h) for h in low["hkl"].tolist()}; H=M["hkl"].astype(int); k=(M["dref"]<2.5)&np.array([tuple(h) not in seen for h in H.tolist()])
    from phridge.contrib.intensity_ll.stein import equal_count_shells
    R={a:np.asarray(M[a])[k] for a in ("hkl","dref","eps","cen","phase","s_cart","obs")}; amp=(M["ec"]*np.sqrt(M["eps"]*M["Sig"]))[k]; I=(M["Zo"]*(M["eps"]*M["Sig"])[:,None])[k]; s=(M["sZ"]*(M["eps"]*M["Sig"])[:,None])[k]; sh=equal_count_shells(1/R["dref"]**2,NS); Sig=np.array([np.mean((I/R["eps"][:,None])[sh==q][R["obs"][sh==q]]) for q in range(NS)])[sh]; den=R["eps"]*Sig
    R.update(shell=sh,Sig=Sig,ec=amp/np.sqrt(den),Zo=np.where(R["obs"],I/den[:,None],0),sZ=np.maximum(np.where(R["obs"],s/den[:,None],1),1e-6)); pickle.dump(R,open(OUT/"high.pkl","wb"),protocol=4)
    print("unseen reflections",len(sh),"of",len(H),"shells",[round(float(R["dref"][sh==q].min()),2) for q in range(NS)],"overlap with fitted set",sum(tuple(h) in seen for h in R["hkl"].tolist()),"%.0fs"%(time.time()-t0))
