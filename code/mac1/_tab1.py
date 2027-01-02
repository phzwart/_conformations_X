"""Table 1 recomputed on the current warp-plus-modifier model.

Rows: the full shared model (rigid, strain, three displacement fields, per-copy B contrast, three
modifier fields) with per-crystal coefficients under the fitted prior (random) and with the prior
widened so the coefficients are effectively unconstrained (fixed). Baseline is the ground state with
scale and B alone, as in the layer table. Reports both reflection partitions, the median gain over
held-out crystals and how many improved."""
import os; os.environ.setdefault("KW","3"); os.environ.setdefault("KB","3")
import numpy as np, pickle, json, inspect, time
import bf
from bf import *

# score2 -> score2h: same fit, but hands back each half's predictive likelihood
exec(inspect.getsource(score2).replace("def score2","def score2h")
     .replace("return float(np.mean(E)),Cs","return float(np.mean(E)),Cs,list(E)"))

t0=time.time(); M=prep(); M["U"]=M["U"]*0
lab,J=setup(0); tt,fx,wi,bi=bf.rows(lab)
bf.LW=np.array([int(tt[i][-1]) for i in wi]); bf.LB=np.array([int(tt[i][-1]) for i in bi])
print("columns ready %.0fs"%(time.time()-t0),flush=True)

rows={}
for k in range(6):
    f=DD/("k33_d0_%d.pkl"%k)
    if not f.exists(): print("missing fold",k,flush=True); continue
    Z=pickle.load(open(f,"rb")); F=Z["F"]; te=Z["te"]
    Rr=F.fx[F.isr]; oth=F.fx[~F.isr]; S=oth[:-1]; mo=oth[-1:]
    for n in te:
        Jn=J[n]; W=Jn[:,F.wi]; Bc=Jn[:,F.bi]; U0=np.zeros(len(Jn),complex)
        cols=[Jn[:,Rr],Jn[:,S],W@F.V[0][:,:KW].astype(np.float32),Jn[:,mo],
              Bc@F.V[1][:,:KB].astype(np.float32)]
        v=np.array([.1**2]*len(Rr)+F.vs[:-1].tolist()+[1.]*KW+[F.vs[-1]]+[1.]*KB)
        X=np.concatenate(cols,1).astype(np.float32)
        # baseline: ground state with scale and B alone
        b_,_,bh = score2h(M,F.snap,n,np.zeros((len(Jn),1),np.float32),np.zeros((1,1)),0,U0)
        r_,_,rh = score2h(M,F.snap,n,X,np.diag(v),0,U0)                 # random: fitted prior
        x_,_,xh = score2h(M,F.snap,n,X,np.diag(v*1e6),0,U0)             # fixed: prior widened
        rows[IDS[n]]=dict(fold=k,base=b_,rand=r_,fixed=x_,
                          base_h=bh,rand_h=rh,fixed_h=xh)
        print("  %s  base %.4f  random %+.4f  fixed %+.4f   %.0fs"
              %(IDS[n],b_,r_-b_,x_-b_,time.time()-t0),flush=True)
        json.dump(rows,open(DD/"tab1_recomputed.json","w"),indent=1)

g_r=np.array([rows[c]["rand"]-rows[c]["base"] for c in rows])
g_f=np.array([rows[c]["fixed"]-rows[c]["base"] for c in rows])
p_r=np.array([[rows[c]["rand_h"][i]-rows[c]["base_h"][i] for c in rows] for i in (0,1)])
p_f=np.array([[rows[c]["fixed_h"][i]-rows[c]["base_h"][i] for c in rows] for i in (0,1)])
print("\n=== Table 1, recomputed on the warp-plus-modifier model, %d crystals ==="%len(rows))
print("  row                  refl part 1 / 2        median gain   improved")
print("  fixed coefficients   %+.4f / %+.4f      %+.4f      %d/%d"
      %(p_f[0].mean(),p_f[1].mean(),np.median(g_f),(g_f>0).sum(),len(g_f)))
print("  random coefficients  %+.4f / %+.4f      %+.4f      %d/%d"
      %(p_r[0].mean(),p_r[1].mean(),np.median(g_r),(g_r>0).sum(),len(g_r)))
print("\n  median paired difference random - fixed: %+.4f"%np.median(g_r-g_f))
print("  layer-table check: mean random gain %.4f against 2.0120-1.9019 = %.4f"%(g_r.mean(),2.0120-1.9019))
