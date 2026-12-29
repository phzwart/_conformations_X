"""How far atoms actually move between crystals, from the authors' own independent refinements.

The trust radius has to come from outside our own fit or it is the penalty weight again.  The authors
refined every ligand crystal separately, so the atomic displacement between their models and the
reference measures the scale directly, with none of our machinery involved.  Reported against what
the shared fields already carry.
"""
import sys,glob; sys.path.insert(0,".")
import low1; from low1 import *
import numpy as np, gemmi
REF={}
for i,a in enumerate(AT): REF[(a[0],a[1],a[2])]=i
files=sorted(glob.glob(str(HERE/"refined"/"*.pdb")))+sorted(glob.glob(str(HERE/"lowocc"/"*"/"phenix_refined.pdb")))
print("refined models found:",len(files),flush=True)
rows=[]
for f in files:
    st=gemmi.read_structure(f); st.remove_hydrogens(); st.remove_alternative_conformations()
    P={}
    for ch in st[0]:
        for r in ch:
            for a in r:
                k=(ch.name,r.seqid.num,a.name)
                if k in REF: P[k]=np.array(a.pos.tolist())
    if len(P)<1500: continue
    ks=[k for k in P if k in REF]; A=np.array([X0_[REF[k]] for k in ks]); B=np.array([P[k] for k in ks])
    # rigid superposition first: the tier is about what is left after pose is taken out
    ca=A.mean(0); cb=B.mean(0); H=(A-ca).T@(B-cb); U,S,Vt=np.linalg.svd(H)
    d=np.sign(np.linalg.det(Vt.T@U.T)); R=Vt.T@np.diag([1,1,d])@U.T
    Bf=(B-cb)@R.T+ca
    dv=np.linalg.norm(Bf-A,axis=1)
    rows.append((f.split("/")[-2] if "lowocc" in f else f.split("/")[-1][:-4],len(ks),
                 float(np.sqrt((dv**2).mean())),float(np.median(dv)),float(np.percentile(dv,95))))
rows.sort(key=lambda r:r[2])
print("\n%-16s %7s %9s %9s %9s"%("model","atoms","rmsd A","median","95th"))
for r in rows[:4]+rows[len(rows)//2-1:len(rows)//2+1]+rows[-4:]:
    print("%-16s %7d %9.3f %9.3f %9.3f"%r)
rm=np.array([r[2] for r in rows])
print("\nover %d models: rmsd mean %.3f A, sd %.3f, range %.3f to %.3f"%(len(rm),rm.mean(),rm.std(),rm.min(),rm.max()))
print("the shared warp fields carry 0.075, 0.063 and 0.040 A rms, so about %.3f A in quadrature"%float(np.sqrt(.075**2+.063**2+.040**2)))
print("ratio of what the authors' independent refinements show to what the fields carry: %.1f"%(rm.mean()/np.sqrt(.075**2+.063**2+.040**2)))
