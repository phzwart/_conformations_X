"""Held-out comparison: three levels against four."""
import os,sys,pickle,numpy as np; sys.path.insert(0,".")
import iw
H3=iw.OUT/"lr"; H4=iw.OUT/"lr4"
def grab(d):
    o={}
    for k in range(6):
        f=d/("k4_d0_%d.pkl"%k)
        if not f.exists(): continue
        z=pickle.load(open(f,"rb"))
        for n,e in z["E"].items(): o[n]=e
    return o
a,b=grab(H3),grab(H4); ks=sorted(set(a)&set(b))
print("crystals scored in both: %d"%len(ks))
if ks:
    keys=[x for x in a[ks[0]] if isinstance(a[ks[0]][x],(int,float))]
    for key in keys:
        va=np.array([a[n][key] for n in ks]); vb=np.array([b[n][key] for n in ks])
        d=vb-va
        print("  %-14s three levels %9.4f   four levels %9.4f   change %+9.4f  (better in %d of %d)"%(
            key,va.mean(),vb.mean(),d.mean(),int((d>0).sum()),len(d)))
