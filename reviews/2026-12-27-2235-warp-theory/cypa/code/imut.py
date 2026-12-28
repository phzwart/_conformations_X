"""Mutants on fixed wild-type components. Order: wild-type components first, whatever is left second.
For each of the six leave-one-out wild-type bases (K=2): the left-out wild type and both mutants are fitted the same way, so they are comparable."""
import os; os.environ["OMP_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from icross import *
from phridge.contrib.intensity_ll.low_rank_series import SeriesFit,Cells,_laplace_cov,free_crystal_loglik,cell_loglik
def mutmat(M,p):
    z=np.load(OUT/"stage1"/(p+".npz")); ix={tuple(h):i for i,h in enumerate(z["hkl"].tolist())}; j=np.array([ix.get(tuple(h),-1) for h in M["hkl"].tolist()]); ob=j>=0; den=M["eps"]*M["Sig"]; Z=np.zeros(len(j)); s=np.ones(len(j)); Z[ob]=(z["I"]/z["G"]**2)[j[ob]]/den[ob]; s[ob]=(z["sI"]/z["G"]**2)[j[ob]]/den[ob]; return Z,s,ob
def basis(M,tr,K):
    r=pickle.load(open(OUT/"part"/("%s_%s_K%d.pkl"%("loo" if len(tr)==5 else "full","".join(map(str,tr)),K)),"rb")); sg=M["sigma_g"][M["shell"]]; vz=np.maximum(np.where(M["cen"],1-sg**2,.5*(1-sg**2)),1e-4); T=r["T"].astype(float); z=r["z"].astype(float); c=list(tr)
    cells=Cells.build(M["Zo"][:,c],M["sZ"][:,c],M["obs"][:,c],M["cen"],M["shell"]); cov=_laplace_cov(z,T,r["A"],(r["D"][cells.shell,cells.n],r["beta"][cells.shell,cells.n]),cells,vz,r["lam"],M["shell"]); return SeriesFit(z,T,r["A"],r["D"],r["beta"],r["lam"],sg*M["ec"],vz,cov)
def one(a):
    tr,who,K=a; f=OUT/"part"/("mut_%s_%s_K%d.pkl"%("".join(map(str,tr)),who,K))
    if f.exists(): return
    t0=time.time(); M=prep(); F=basis(M,tr,K)
    if who in MUT: Z,s,ob=mutmat(M,who)
    else: n=WT6.index(who); Z,s,ob=M["Zo"][:,n],M["sZ"][:,n],M["obs"][:,n]
    half=np.random.default_rng(8).random(len(Z))<.5; o={}
    for use in(True,False): o[use]=free_crystal_loglik(F,Z,s,ob,M["cen"],M["shell"],half,~half,use_series=use,max_iter=40)
    q=o[True]; a_=np.array(q["a"]); r=np.nonzero(ob)[0]; c=np.r_[1,a_]; x=F.theta()[r]@c; pv=np.einsum("j,ijk,k->i",c,F.cov[r],c); D_=np.array(q["D"])[M["shell"][r]]; b=np.array(q["beta"])[M["shell"][r]]
    ce=Cells(r,np.zeros(len(r),int),Z[r],np.maximum(s[r],1e-6),M["cen"][r].astype(bool),M["shell"][r],np.array([0]),np.arange(len(r)),np.array([0]),1,1); l,g,h=cell_loglik(x,(D_,b),ce,derivs=2); w=np.maximum(-h,1e-3)
    pickle.dump(dict(who=who,tr=tr,K=K,a=a_,gain=q["eval_mean"]-o[False]["eval_mean"],ev=q["eval_mean"],rows=r,res=np.clip(g/w,-3,3),w=1/(1/w+pv),D=q["D"],beta=q["beta"],z=x),open(f,"wb")); print(who,"basis",tr,"K",K,"a",a_.round(2).tolist(),"gain %.3f"%(q["eval_mean"]-o[False]["eval_mean"]),"%.0fs"%(time.time()-t0),flush=True)
if __name__=="__main__":
    full=tuple(range(6)); J=[]
    for n in full:
        tr=tuple(x for x in full if x!=n); J+=[(tr,WT6[n],2),(tr,MUT[0],2),(tr,MUT[1],2)]
    J+=[(full,m,2) for m in MUT]
    from multiprocessing import get_context
    with get_context("spawn").Pool(2) as pool:
        for _ in pool.imap(one,J,chunksize=1): pass
    print("DONE")
