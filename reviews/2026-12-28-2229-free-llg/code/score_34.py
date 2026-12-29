"""Free log-likelihood by layer with intervals and random controls, 34 crystals.
Cells as run, in order; later cells use names set by earlier ones."""

import os,pickle,numpy as np,pandas as pd,json
F=os.environ["CS_WORKDIR"]+"/.cache/fit"; IDS=json.load(open(F+"/ids.json")); g=lambda n,s=0:pickle.load(open(F+"/d2.5/free_%s_%d.pkl"%(n,s),"rb"))
E={k:g(k) for k in("scale","rigid","stretch","warp","B","density")}; Rn={k:[g(k+"-random",s) for s in range(3)] for k in("warp","B","density")}; fr=E["scale"]["fr"]; nf=fr.sum()
rg=np.random.default_rng(0); ix=rg.integers(0,nf,(4000,nf))
def comp(a,b,key="LF"):
    d=a[key][fr]-b[key][fr]; m=np.nanmean(d,1); pc=np.nanmean(d,0); bt=m[ix].mean(1); return np.nanmean(d),np.quantile(bt,[.025,.975]),int((pc>0).sum()),pc,np.nansum(d,0)
P=[("rigid","scale"),("stretch","rigid"),("warp","stretch"),("B","warp"),("density","B"),("B","scale"),("density","scale")]
for key in("LF","LM"):
    print("series" if key=="LF" else "atomic model alone")
    for a,b in P:
        if key=="LM" and "density" in a: continue
        m,ci,k,pc,su=comp(E[a],E[b],key); print("  %-8s over %-8s %.4f [%.4f, %.4f] crystals better %2d/34  sum of free LL over crystals %.0f, per crystal median %.1f"%(a,b,m,*ci,k,su.sum(),np.median(su)))
print("random"); 
for a,b in(("warp","stretch"),("B","warp"),("density","B")):
    for s in range(3): m,ci,k,_,_=comp(Rn[a][s],E[b]); m2,c2,k2,_,_=comp(E[a],Rn[a][s]); print("  random %-7s over %-7s %.4f [%.4f, %.4f] %d/34 | true over random %.4f [%.4f, %.4f] %d/34"%(a,b,m,*ci,k,m2,*c2,k2))
sh=E["scale"]["sh"]; print("warp gain by shell",[round(float(np.nanmean((E["warp"]["LF"]-E["stretch"]["LF"])[fr&(sh==s)])),4) for s in range(10)])
print("P0102, P0113 warp gain",[round(comp(E["warp"],E["stretch"])[3][i],4) for i in(IDS.index("UCSF-P0102"),IDS.index("UCSF-P0113"))]); q=[i for i in range(34) if IDS[i][-4:] not in("0102","0113")]; d=np.nanmean((E["warp"]["LF"]-E["stretch"]["LF"])[fr][:,q],1); print("without them %.4f"%d.mean(),np.quantile(d[ix].mean(1),[.025,.975]).round(4))
# totals as minus log-likelihood per crystal
T=pd.DataFrame({"crystal":IDS}); 
for k in E: T["free_minus_LL_"+k]=(-np.nansum(E[k]["LF"][fr],0)).round(2)
T.to_csv("mac1_free_LL.csv",index=False); print(T.drop(columns="crystal").mean().round(1).to_dict(),nf)

