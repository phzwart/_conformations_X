"""Does the sign term in R's response explain which crystals R-free prefers the field in?

R's first-order response is a signed linear form, dR = sum_h s_h k d|Fc|_h / sum_h |Fo|_h with
s_h = -sign(|Fo|_h - k|Fc|_h), so it has no definite sign. The likelihood's response is the
positive-definite form already reported. For each held-out crystal and reflection half this script
computes the predicted dR at first order, the fraction of reflections the field moves toward the
observed amplitude, and the measured change, all on the same held-out reflections."""
import os; os.environ.setdefault("KW","3"); os.environ.setdefault("KB","3")
import numpy as np, pickle, json, time
import bf
from bf import *

t0=time.time()
M=prep(); UFULL=M["U"].copy(); M["U"]=M["U"]*0
lab,J=setup(0); tt,fx,wi,bi=bf.rows(lab)
bf.LW=np.array([int(tt[i][-1]) for i in wi]); bf.LB=np.array([int(tt[i][-1]) for i in bi])
root=np.sqrt(M["eps"]*M["Sig"]); sh=M["shell"]; EC=M["ec"]
print("columns ready %.0fs"%(time.time()-t0),flush=True)

OUT=[]
for k in range(6):
    fz=DD/("k33_d0_%d.pkl"%k); fs=DD/("sens_state_%d.pkl"%k)
    if not (fz.exists() and fs.exists()): print("missing fold",k,flush=True); continue
    F=pickle.load(open(fz,"rb"))["F"]; te=pickle.load(open(fz,"rb"))["te"]
    keep=pickle.load(open(fs,"rb"))
    Rr=F.fx[F.isr]; oth=F.fx[~F.isr]; S=oth[:-1]; mo=oth[-1:]
    for n in te:
        if n not in keep: continue
        Jn=J[n]; W=Jn[:,F.wi]; Bc=Jn[:,F.bi]
        X=np.concatenate([Jn[:,Rr],Jn[:,S],W@F.V[0][:,:KW].astype(np.float32),Jn[:,mo],
                          Bc@F.V[1][:,:KB].astype(np.float32)],1).astype(np.float32)
        gs=F.snap.gsc; Xg=X*gs[:,None].astype(np.float32)
        a,b=keep[n]["wsl"]; wsl=slice(a,b); Zn=M["Zo"][:,n]
        for hi,(c,c0,aa,be,D,vv,x,r,e) in enumerate(keep[n]["St"]):
            base=(M["R0"]@c0)*gs
            c_on=c.copy().astype(float)
            c_off=c.copy().astype(float); c_off[wsl]=0.0          # the field switched off
            A_on =np.abs(UFULL[:,n]+EC+base+Xg@c_on.astype(np.float32))*root
            A_off=np.abs(UFULL[:,n]+EC+base+Xg@c_off.astype(np.float32))*root
            Fo=np.sqrt(np.maximum(Zn,0.))*root
            m=e                                                    # held-out reflections
            num_p=den=0.; tow=0; tot=0
            for s_ in range(NS):
                mm=m[sh[m]==s_]
                if len(mm)<5: continue
                kk=(Fo[mm]*A_off[mm]).sum()/max((A_off[mm]*A_off[mm]).sum(),1e-30)
                res=Fo[mm]-kk*A_off[mm]; d=kk*(A_on[mm]-A_off[mm])
                num_p+=-(np.sign(res)*d).sum(); den+=np.abs(Fo[mm]).sum()
                tow+=int((np.sign(res)*np.sign(d)>0).sum()); tot+=len(mm)
            OUT.append(dict(crystal=IDS[n],half=hi,fold=k,
                            dR_pred=float(num_p/max(den,1e-30)),
                            frac_toward=float(tow/max(tot,1)),n=int(tot)))
        print("  %s %.0fs"%(IDS[n],time.time()-t0),flush=True)
json.dump(OUT,open(DD/"rfree_sign_mechanism.json","w"),indent=1)
print("wrote rfree_sign_mechanism.json, %d rows"%len(OUT),flush=True)
