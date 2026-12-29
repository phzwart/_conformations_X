"""Bond and angle restraints to the starting model's own geometry.

No monomer library is needed: the target values are the distances and angles the deposited model
already has, so the restraint keeps the model where it is rather than pulling it to ideal values.
Connectivity comes from interatomic distance within a residue plus the peptide link.
"""
import sys; sys.path.insert(0,".")
import low1; from low1 import *
import numpy as np, torch
from phridge.worker.geometry.energy import _RestraintTables

BOND_SIG=0.02      # A
ANGLE_SIG=3.0      # degrees

def connectivity(cut=1.95):
    """bonded pairs: heavy atoms within a residue, plus C-N across the peptide link"""
    X=X0_; key=[(a[0],a[1]) for a in AT]; nm=[a[2] for a in AT]
    byres={}
    for i,k in enumerate(key): byres.setdefault(k,[]).append(i)
    pairs=set()
    for k,idx in byres.items():
        P=X[idx]
        D=np.linalg.norm(P[:,None]-P[None],axis=2)
        for a in range(len(idx)):
            for b in range(a+1,len(idx)):
                if D[a,b]<cut: pairs.add((idx[a],idx[b]))
    # peptide link: C of residue r to N of residue r+1 in the same chain
    pos={k:i for i,k in enumerate(key)}
    for (ch,rs),idx in byres.items():
        c=[i for i in idx if nm[i]=="C"]; n2=byres.get((ch,rs+1))
        if not c or not n2: continue
        n=[i for i in n2 if nm[i]=="N"]
        if n and np.linalg.norm(X[c[0]]-X[n[0]])<cut: pairs.add((min(c[0],n[0]),max(c[0],n[0])))
    return sorted(pairs)

def tables(device="cpu",dtype=torch.float64):
    """restraint tables at the starting geometry"""
    B=connectivity(); X=X0_
    bi=np.array(B,np.int64)
    d0=np.linalg.norm(X[bi[:,0]]-X[bi[:,1]],axis=1)
    adj={}
    for a,b in B: adj.setdefault(a,[]).append(b); adj.setdefault(b,[]).append(a)
    A=[]
    for c,ns in adj.items():
        for p in range(len(ns)):
            for q in range(p+1,len(ns)): A.append((ns[p],c,ns[q]))
    ai=np.array(sorted(A),np.int64)
    u=X[ai[:,0]]-X[ai[:,1]]; v=X[ai[:,2]]-X[ai[:,1]]
    cosv=(u*v).sum(1)/(np.linalg.norm(u,axis=1)*np.linalg.norm(v,axis=1))
    a0=np.degrees(np.arccos(np.clip(cosv,-1,1)))
    t=lambda a,d=dtype: torch.as_tensor(np.ascontiguousarray(a),dtype=d,device=device)
    ti=lambda a: torch.as_tensor(np.ascontiguousarray(a),dtype=torch.long,device=device)
    z=torch.zeros(0,dtype=dtype,device=device); zi=torch.zeros((0,4),dtype=torch.long,device=device)
    return _RestraintTables(
        bond_i=ti(bi), bond_d0=t(d0), bond_w=t(np.full(len(bi),1.0/BOND_SIG**2)),
        bond_slack=t(np.zeros(len(bi))),
        angle_i=ti(ai), angle_d0=t(a0), angle_w=t(np.full(len(ai),1.0/ANGLE_SIG**2)),
        dih_i=zi, dih_d0=z, dih_w=z, dih_period=z), dict(nbond=len(bi),nangle=len(ai))
