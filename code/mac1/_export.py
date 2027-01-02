"""Export the fitted coefficients and shared fields for the repository."""
import os; os.environ.setdefault("KW","3"); os.environ.setdefault("KB","3")
import numpy as np, pickle, json, csv, pathlib
import bf
from bf import *
OUT=pathlib.Path(os.environ.get("EXPORT_DIR","export")); OUT.mkdir(parents=True,exist_ok=True)

Z=pickle.load(open(DD/"k33_d0_all.pkl","rb")); F=Z["F"]
print("fit over all crystals; F holds:", [k for k in vars(F) if not k.startswith("_")][:14])
al=getattr(F,"al",None); be=getattr(F,"be",None)
print("coefficient arrays:", None if al is None else np.shape(al), None if be is None else np.shape(be))

# shared fields over atoms: V[0] is 450 warp columns x KW, V[1] is 136 modifier columns x KB
V0=np.asarray(F.V[0]); V1=np.asarray(F.V[1])
print("V0", V0.shape, " V1", V1.shape, " atoms", len(AT))

# per-crystal coefficients
if al is not None:
    A=np.asarray(al); B=np.asarray(be) if be is not None else np.zeros((A.shape[0],0))
    with open(OUT/"coefficients.csv","w",newline="") as fh:
        w=csv.writer(fh)
        w.writerow(["crystal"]+["displacement_%d"%(i+1) for i in range(A.shape[1])]
                              +["modifier_%d"%(i+1) for i in range(B.shape[1])])
        for i,c in enumerate(IDS):
            w.writerow([c]+[("%.6g"%x) for x in A[i]]+[("%.6g"%x) for x in (B[i] if B.size else [])])
    print("wrote coefficients.csv", A.shape, B.shape)

np.savez_compressed(OUT/"shared_fields.npz",
    warp_columns=V0.astype(np.float32), modifier_columns=V1.astype(np.float32),
    atom_chain=np.array([a[0] for a in AT]), atom_resseq=np.array([a[1] for a in AT]),
    atom_element=np.array([a[3] for a in AT]), atom_b=np.array([a[5] for a in AT], np.float32),
    atom_xyz=np.array([a[4] for a in AT], np.float32),
    level_of_warp_column=bf.LW if bf.LW is not None else np.array([]),
    level_of_modifier_column=bf.LB if bf.LB is not None else np.array([]))
print("wrote shared_fields.npz")
for src,dst in [(DD/"sens_summary.json","rfree_sensitivity.json"),
                (pathlib.Path("sens_summary.json"),"rfree_sensitivity.json"),
                (DD/"tab1_recomputed.json","table1_recomputed.json")]:
    if src.exists(): (OUT/dst).write_bytes(src.read_bytes()); print("copied",dst)
print("DONE", sorted(p.name for p in OUT.iterdir()))
