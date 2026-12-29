
import sys; sys.path.insert(0,".")
from rot import *
ONLY=[("A",150),("B",90),("A",107),("B",163),("A",148),("A",166),
      ("A",105),("B",104),("B",99),("B",105),("B",102),("B",132)]
RES=model(); print("of the union list, side chains that can turn:",[(k[0]+str(k[1]),RES[k][0]) for k in ONLY if k in RES],flush=True)
o=scan(angles=range(20,360,20),chi2=True,only=[k for k in ONLY if k in RES],out="rot_union.pkl")
import numpy as np
print("\n%-16s %-5s %-5s  %8s %8s %8s %8s"%("residue","chi","ang","best occ","crystal","mean","sd"))
best={}
for (ch,rs,nm,ci,ang),f in o.items():
    i=int(np.argmax(np.abs(f))); z=(abs(f[i])-abs(f).mean())/(abs(f).std()+1e-12)
    key=(ch,rs,nm)
    if key not in best or z>best[key][0]: best[key]=(z,ci,ang,f[i],i,f.mean(),f.std())
for k,(z,ci,ang,v,i,m,s) in sorted(best.items(),key=lambda t:-t[1][0]):
    print("%-16s %-5d %-5d  %8.3f %8d %8.3f %8.3f   %.1f sd above the rest"%(k[0]+str(k[1])+" "+k[2],ci,ang,v,i,m,s,z))
