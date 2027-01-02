"""Does R-free take its minimum at the amplitude where the likelihood peaks?

Per crystal and per reflection half, a quadratic is fitted to each curve over the window where both are
well approximated, and its vertex located. The likelihood's vertex sits at t = 1 by construction, since
the coefficients were fitted there; the question is where R-free's sits."""
import json, numpy as np, statistics as st
from math import comb
D=json.load(open("d2.5/bf/sens_nll_vs_r.json"))
W=(0.4,1.6)                      # window for the local quadratic
def vertex(ts,ys,sign):
    t=np.array(ts); y=np.array(ys)*sign
    m=(t>=W[0])&(t<=W[1])
    if m.sum()<4: return None
    c=np.polyfit(t[m],y[m],2)
    if c[0]>=0: return None      # needs a maximum
    return -c[1]/(2*c[0])
rows={}
for r in D:
    rows.setdefault((r["crystal"],r["half"]),[]).append(r)
tn=[]; tr=[]; keys=[]
for k,v in rows.items():
    v=sorted(v,key=lambda r:r["t"])
    ts=[r["t"] for r in v]
    a=vertex(ts,[r["ll"] for r in v],+1)                     # likelihood: maximum
    b=vertex(ts,[r["R_free_all"] for r in v],-1)             # R-free: minimum
    if a and b and 0<a<3 and 0<b<3: tn.append(a); tr.append(b); keys.append(k)
tn=np.array(tn); tr=np.array(tr); d=tr-tn
print("curve pairs fitted: %d (%d crystals x 2 halves)"%(len(tn),len(tn)//2))
print("  likelihood vertex   median %.3f   (1.000 expected by construction)   IQR %.3f-%.3f"
      %(np.median(tn),*np.percentile(tn,[25,75])))
print("  R-free vertex       median %.3f   IQR %.3f-%.3f"%(np.median(tr),*np.percentile(tr,[25,75])))
print("  paired difference   median %+.3f   mean %+.3f   sd %.3f"%(np.median(d),d.mean(),d.std(ddof=1)))
k=int((d<0).sum()); n=len(d); p=sum(comb(n,i) for i in range(k,n+1))/2**n
print("  R-free vertex below the likelihood's in %d of %d  (sign test p = %.2e)"%(k,n,p))
# per crystal, averaging the two halves
per={}
for (c,h),a,b in zip(keys,tn,tr): per.setdefault(c,[]).append((a,b))
pc=[(np.mean([x[0] for x in v]),np.mean([x[1] for x in v])) for v in per.values() if len(v)==2]
dn=np.array([b-a for a,b in pc]); k2=int((dn<0).sum()); n2=len(dn)
p2=sum(comb(n2,i) for i in range(k2,n2+1))/2**n2
print("\n  per crystal (halves averaged): %d crystals, R-free vertex lower in %d (p = %.2e)"%(n2,k2,p2))
print("  median likelihood vertex %.3f | median R-free vertex %.3f | median shortfall %.1f%% of the fitted amplitude"
      %(np.median([a for a,b in pc]),np.median([b for a,b in pc]),100*(1-np.median([b for a,b in pc])/np.median([a for a,b in pc]))))
json.dump(dict(t_nll=[a for a,b in pc],t_rfree=[b for a,b in pc],crystals=[c for c,v in per.items() if len(v)==2]),
          open("d2.5/bf/argmin_rfree_vs_nll.json","w"),indent=1)
print("\nwrote argmin_rfree_vs_nll.json")
