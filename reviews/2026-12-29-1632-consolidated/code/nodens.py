"""Displacement-only series: the shared density components are removed from the FIT, not
just from the scoring.  Model = scale/B + solvent + rigid + stretch + warp 1..4 at
20, 14.14, 10, 7.07 A.  Same six held-out folds, same derivative columns as the
four-level fit, so the scores are comparable layer by layer with d2.5/lr4."""
import os,sys; sys.path.insert(0,".")
os.environ.setdefault("KW","4")
import iw
iw.LEN=[20*2**(-l/2) for l in range(4)]
import lrN as lr
from lrN import *
import time,pickle,numpy as np
from collections import Counter
D4=OUT/"lr4"                      # read the existing four-level columns
DN=OUT/"nodens"; DN.mkdir(exist_ok=True)
lr.DD=D4; iw.DD=D4                # fields() and J*.npy come from lr4
lr.KD=0                           # the whole point: no density layer in the fit

def layers_nodens(M,F,n,Jn):
    e={}; f=F.fx; R=f[F.isr]; S=f[~F.isr]
    rg=np.random.default_rng(1000+n); Vr=rg.normal(size=F.V.shape)*np.sqrt(F.s2[F.lev])[:,None]
    Vr*=np.sqrt((F.V**2).sum(0)/(Vr**2).sum(0)); W=Jn[:,F.wi]; U0=np.zeros(len(Jn),complex)
    def sc(name,k,V=F.V,st=True,rig=True):
        cols=[];v=[]
        if rig: cols.append(Jn[:,R]); v+=[.1**2]*len(R)
        if st:  cols.append(Jn[:,S]); v+=F.vs.tolist()
        if k:   cols.append(W@V[:,:k].astype(np.float32)); v+=[1.]*k
        X=np.concatenate(cols,1).astype(np.float32) if cols else np.zeros((len(Jn),1),np.float32)
        e[name],q=score2(M,F,n,X,np.diag(v) if cols else np.zeros((1,1)),0,U0); return q
    sc("scale and B",0,st=False,rig=False); sc("rigid",0,st=False); sc("stretch",0)
    for k in range(1,lr.KW+1): sc("warp %d"%k,k)
    sc("random %d"%lr.KW,lr.KW,V=Vr); sc("random 2",2,V=Vr)
    return e
lr.layers3=layers_nodens

def run(k,outer=16):
    fn=DN/("nodens_%s.pkl"%k)
    if fn.exists(): print("fold",k,"already done",flush=True); return
    t0=time.time(); M=prep(); M["U"]=M["U"]*0; lab=lr.fields(0)[1]
    J={m:np.load(D4/("J0_%02d.npy"%m),mmap_mode="r") for m in range(N)}
    te=[] if k=="all" else FOLDS[k].tolist(); tr=[i for i in range(N) if i not in te]
    F=lr.fit3(M,J,lab,tr,outer=outer,log="nodens fold %s"%k)
    print("fold",k,"fit %.0fs"%(time.time()-t0),flush=True); E={}
    for n in te:
        E[n]=layers_nodens(M,F,n,np.asarray(J[n]))
        print(IDS[n],{a:round(v,4) for a,v in E[n].items()},flush=True)
    pickle.dump(dict(F=F,E=E,te=te,tr=tr,lab=lab),open(fn,"wb"))

if __name__=="__main__":
    t0=time.time(); lab=lr.fields(0)[1]
    print("levels %s  columns %d"%(["%.2f"%r for r in iw.LEN],len(lab)),flush=True)
    for k in (["all"]+list(range(6))):
        run(k); print("== fold",k,"done %.0fs"%(time.time()-t0),flush=True)
    print("DONE %.0fs"%(time.time()-t0),flush=True)
