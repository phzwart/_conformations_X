"""Six independent warm wild-type crystals only. Cross-fitting over all partitions of the crystals."""
import os; os.environ["OMP_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from iseries import *
import torch; torch.set_num_threads(1)
from itertools import combinations
def prep():
    f=OUT/"M6.pkl"
    if f.exists(): return pickle.load(open(f,"rb"))
    from phridge.contrib.intensity_ll.ground_state import GroundStateOptions,fit_joint
    M=build_matrix(WT6,NSH,1.0)       # every reflection seen in all six crystals, so any partition uses the same set
    sub=np.random.default_rng(0).permutation(len(M["ec"]))[:5000]
    g=fit_joint(M["Zo"][sub],M["sZ"][sub],M["obs"][sub],M["ec"][sub],M["cen"][sub],M["shell"][sub],NSH,M["sa1"],GroundStateOptions(em_iterations=8,rho_grid=11,sigma_g_grid=13,n_scan=40,n_fine=32),verbose=False)
    M["sigma_g"],M["rho"]=g["sigma_g"],g["rho"]; M["ll"]=g["loglik_history"]
    for k in("data","keys","idx"): M.pop(k)
    pickle.dump(M,open(f,"wb")); return M
def job(a):
    kind,tr,te,K=a; f=OUT/"part"/("%s_%s_K%d.pkl"%(kind,"".join(map(str,tr)),K))
    if f.exists(): return
    from phridge.contrib.intensity_ll.low_rank_series import free_crystal_loglik,tweedie_stein
    t0=time.time(); M=prep(); tr=list(tr); F=fit(M,K,cols=tr,no=3); r=dict(kind=kind,tr=tr,te=list(te),K=K,T=F.T.astype(np.float32),A=F.A,z=F.z.astype(np.float32),lam=F.lam,D=F.D,beta=F.beta)
    if K: tw,sn=tweedie_stein(F,M["Zo"][:,tr],M["sZ"][:,tr],M["obs"][:,tr],M["cen"],M["shell"]); r["stein"]=sn[:,1:].astype(np.float32); r["covT"]=np.diagonal(F.cov,axis1=1,axis2=2)[:,1:].astype(np.float32)
    if kind!="half" and te:
        half=np.random.default_rng(8).random(len(M["ec"]))<.5; r["score"]={}; r["a"]={}
        for n in te:
            for use in ([True,False] if K else [False]):
                v=[free_crystal_loglik(F,M["Zo"][:,n],M["sZ"][:,n],M["obs"][:,n],M["cen"],M["shell"],x,y,use_series=use,max_iter=40) for x,y in((half,~half),(~half,half))]
                r["score"][n,use]=np.mean([q["eval_mean"] for q in v]); 
                if use: r["a"][n]=[q["a"] for q in v]
    r["sec"]=time.time()-t0; pickle.dump(r,open(f,"wb")); print(kind,tr,"K",K,"%.0fs"%r["sec"],r.get("score"),flush=True)
def jobs():
    n=6; full=tuple(range(n)); J=[("full",full,(),K) for K in(0,1,2,3)]
    for K in(0,1,2): J+=[("loo",tuple(x for x in full if x!=o),(o,),K) for o in full]
    J+=[("half",c,(),1) for c in combinations(full,3)]
    for K in(0,1): J+=[("l2o",tuple(x for x in full if x not in o),o,K) for o in combinations(full,2)]
    J+=[("loo",tuple(x for x in full if x!=o),(o,),3) for o in full]
    return J
if __name__=="__main__":
    (OUT/"part").mkdir(exist_ok=True); t0=time.time(); M=prep(); print("reflections",len(M["ec"]),"sigma_g",np.round(M["sigma_g"],3).tolist(),"%.0fs"%(time.time()-t0),flush=True)
    from multiprocessing import get_context
    with get_context("spawn").Pool(2) as pool:
        for _ in pool.imap(job,jobs(),chunksize=1): pass
    print("DONE %.0fs"%(time.time()-t0))
