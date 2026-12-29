"""Per-atom displacement: what the shared fields produce, against what independent refinement shows.

Both as the same quantity, the magnitude of an atom's displacement, so median against median.
"""
import sys,glob,pickle; sys.path.insert(0,".")
import low1; from low1 import *
import numpy as np, gemmi
# --- what the fields produce, per atom, across the 34 crystals
z=pickle.load(open(OUT/"lr"/"k4_d0_all.pkl","rb")); F=z["F"]
B,_=__import__("lr").fields(0); W=B[:,F.wi]; NAt=W.shape[0]//3
al=np.asarray(F.al); vk=[(W@F.V[:,k]).reshape(NAt,3) for k in range(F.V.shape[1])]
# the actual displacement of each crystal: sum_k a_nk v_k
D=np.stack([sum(al[n,k]*vk[k] for k in range(len(vk))) for n in range(al.shape[0])])   # (34, NA, 3)
dfield=np.linalg.norm(D,axis=2)                       # (34, NA) per crystal per atom
print("fields, per-atom displacement magnitude over 34 crystals x %d atoms:"%NAt)
print("   median %.4f A   95th %.4f   rms %.4f   max %.4f"%(
    np.median(dfield),np.percentile(dfield,95),float(np.sqrt((dfield**2).mean())),dfield.max()),flush=True)
print("   per-crystal rms: mean %.4f A, range %.4f to %.4f"%(
    np.sqrt((dfield**2).mean(1)).mean(),np.sqrt((dfield**2).mean(1)).min(),np.sqrt((dfield**2).mean(1)).max()),flush=True)
# --- what independent refinement shows, same quantity
REF={(a[0],a[1],a[2]):i for i,a in enumerate(AT)}
files=sorted(glob.glob(str(HERE/"refined"/"*.pdb")))+sorted(glob.glob(str(HERE/"lowocc"/"*"/"phenix_refined.pdb")))
alld=[]
for f in files:
    st=gemmi.read_structure(f); st.remove_hydrogens(); st.remove_alternative_conformations()
    P={}
    for ch in st[0]:
        for r in ch:
            for a in r:
                k=(ch.name,r.seqid.num,a.name)
                if k in REF: P[k]=np.array(a.pos.tolist())
    if len(P)<1500: continue
    ks=list(P); A=np.array([X0_[REF[k]] for k in ks]); Bm=np.array([P[k] for k in ks])
    ca,cb=A.mean(0),Bm.mean(0); H=(A-ca).T@(Bm-cb); U,S,Vt=np.linalg.svd(H)
    R=Vt.T@np.diag([1,1,np.sign(np.linalg.det(Vt.T@U.T))])@U.T
    alld.append(np.linalg.norm((Bm-cb)@R.T+ca-A,axis=1))
dref=np.concatenate(alld)
print("\nindependent refinement, same quantity over %d models:"%len(alld))
print("   median %.4f A   95th %.4f   rms %.4f   max %.4f"%(
    np.median(dref),np.percentile(dref,95),float(np.sqrt((dref**2).mean())),dref.max()),flush=True)
print("\nratio, refinement over fields, like for like:")
for nm,fn in (("median",np.median),("75th",lambda a:np.percentile(a,75)),("95th",lambda a:np.percentile(a,95)),
              ("rms",lambda a:np.sqrt((a**2).mean()))):
    print("   %-7s %.4f / %.4f = %.1f"%(nm,fn(dref),fn(dfield),fn(dref)/fn(dfield)),flush=True)
