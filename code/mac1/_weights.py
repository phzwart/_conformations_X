"""Where each statistic puts its weight, and whether its total is normal.

R = sum|Fo - kFc| / sum|Fo|: a reflection's share of the response scales with its own |F|, so strong
low-angle reflections dominate. The likelihood adds |dF|^2/2sigma^2 per reflection: inverse-variance,
the information weight. Same decomposition answers both: concentration, and the CLT behaviour of the
total. Uses the fitted states saved by _sens.py, so nothing is refitted."""
import os, sys, pickle, json, numpy as np
os.environ.setdefault("KW","3"); os.environ.setdefault("KB","3")
import bf
from bf import *

M=prep(); UFULL=M["U"].copy(); M["U"]=M["U"]*0
lab,J=setup(0); tt,fx,wi,bi=bf.rows(lab)
bf.LW=np.array([int(tt[i][-1]) for i in wi]); bf.LB=np.array([int(tt[i][-1]) for i in bi])
root=np.sqrt(M["eps"]*M["Sig"]); sh=M["shell"]; EC=M["ec"]; dref=M["dref"]

dLL=[]; dR=[]; FO=[]; DD_=[]; SH=[]; IOS=[]; percry=[]
for k in range(6):
    sf=DD/("sens_state_%d.pkl"%k); ff=DD/("k33_d0_%d.pkl"%k)
    if not (sf.exists() and ff.exists()): print("missing fold",k,flush=True); continue
    keep=pickle.load(open(sf,"rb")); Zf=pickle.load(open(ff,"rb")); F=Zf["F"]
    Rr=F.fx[F.isr]; oth=F.fx[~F.isr]; S=oth[:-1]; mo=oth[-1:]
    for n,rec in keep.items():
        Jn=J[n]; W=Jn[:,F.wi]; Bc=Jn[:,F.bi]
        X=np.concatenate([Jn[:,Rr],Jn[:,S],W@F.V[0][:,:KW].astype(np.float32),Jn[:,mo],
                          Bc@F.V[1][:,:KB].astype(np.float32)],1).astype(np.float32)
        a0,a1=rec["wsl"]; gs=F.snap.gsc; Xg=X*gs[:,None].astype(np.float32)
        Zn,sn=M["Zo"][:,n],M["sZ"][:,n]; Fo=np.sqrt(np.maximum(Zn,0.))*root
        gtot=0.
        for (c,c0,aa,be,D,vv,x,r,e) in rec["St"]:
            base=(M["R0"]@c0)*gs
            off1=base+Xg@c.astype(np.float32)
            c_0=c.copy().astype(float); c_0[a0:a1]=0.; off0=base+Xg@c_0.astype(np.float32)
            L1=loglik(M,Zn,sn,x,np.sqrt(np.maximum(vv,1e-12)),D[sh],be[sh],off1.real,off1.imag,e)
            L0=loglik(M,Zn,sn,x,np.sqrt(np.maximum(vv,1e-12)),D[sh],be[sh],off0.real,off0.imag,e)
            Ac1=np.abs(UFULL[:,n]+EC+off1)*root; Ac0=np.abs(UFULL[:,n]+EC+off0)*root
            # per-shell scale from the t=0 model, held fixed so the difference is the field alone
            k_=np.ones(NS)
            for s_ in range(NS):
                m=(sh==s_)&np.isin(np.arange(len(sh)),e)
                if m.sum()>=5: k_[s_]=(Fo[m]*Ac0[m]).sum()/max((Ac0[m]*Ac0[m]).sum(),1e-30)
            den=np.abs(Fo[e]).sum()
            d_=(np.abs(Fo[e]-k_[sh[e]]*Ac1[e])-np.abs(Fo[e]-k_[sh[e]]*Ac0[e]))/den
            dLL.append(L1-L0); dR.append(d_); FO.append(Fo[e]); DD_.append(dref[e]); SH.append(sh[e])
            IOS.append((Zn/np.maximum(sn,1e-12))[e]); gtot+=float((L1-L0).mean())
        percry.append((IDS[n],gtot/len(rec["St"])))
dLL=np.concatenate(dLL); dR=np.concatenate(dR); FO=np.concatenate(FO); DD_=np.concatenate(DD_); SH=np.concatenate(SH)
print("\nreflection contributions pooled: %d"%len(dLL))

def conc(w,name):
    """share of the total |response| carried by deciles of |Fo|, strongest first"""
    o=np.argsort(-FO); a=np.abs(w)[o]; cum=np.cumsum(a)/a.sum(); n=len(a)
    q=[cum[int(n*f)-1] for f in (.05,.1,.25,.5)]
    print("  %-26s top 5%%: %.3f   top 10%%: %.3f   top 25%%: %.3f   top 50%%: %.3f"%(name,*q))
    return q
print("\nshare of the response by |Fo| rank (1.0 = all of it):")
qR=conc(dR,"R-free"); qL=conc(dLL,"log-likelihood")

print("\nmean response per reflection by |Fo| quintile (weakest to strongest):")
e5=np.quantile(FO,[0,.2,.4,.6,.8,1.]); 
for i in range(5):
    m=(FO>=e5[i])&(FO<=e5[i+1])
    print("   Q%d  |Fo| %7.0f-%7.0f   dR %+10.3e   dLL %+10.3e   n %6d"
          %(i+1,e5[i],e5[i+1],np.abs(dR[m]).sum()/np.abs(dR).sum(),np.abs(dLL[m]).sum()/np.abs(dLL).sum(),m.sum()))

print("\nnormality of the per-crystal held-out gain (n=%d):"%len(percry))
v=np.array([x[1] for x in percry])
print("   mean %+.5f  sd %.5f  min %+.5f  max %+.5f"%(v.mean(),v.std(ddof=1),v.min(),v.max()))
print("   skew %+.3f  excess kurtosis %+.3f"%(float(((v-v.mean())**3).mean()/v.std()**3),
                                              float(((v-v.mean())**4).mean()/v.std()**4-3)))
try:
    from scipy import stats
    W,p=stats.shapiro(v); print("   Shapiro-Wilk W %.4f  p %.4f"%(W,p))
    print("   z of the mean %.1f"%(v.mean()/(v.std(ddof=1)/np.sqrt(len(v)))))
except Exception as ex: print("   scipy:",ex)

print("\nCLT of the total over reflections (one crystal-half, the pooled contributions):")
s=dLL; print("   per-reflection dLL: mean %+.3e sd %.3e skew %+.2f kurt %+.2f"
             %(s.mean(),s.std(),float(((s-s.mean())**3).mean()/s.std()**3),
               float(((s-s.mean())**4).mean()/s.std()**4-3)))
print("   largest single reflection's share of the total: dLL %.4f   dR %.4f"
      %(np.abs(dLL).max()/np.abs(dLL).sum(), np.abs(dR).max()/np.abs(dR).sum()))
json.dump(dict(qR=qR,qL=qL,percry=percry),open("weights_summary.json","w"),indent=1)
print("\nwrote weights_summary.json")
