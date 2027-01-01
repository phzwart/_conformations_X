"""Peaks assigned correctly: symmetry images deduplicated, each peak given to the one atom
it is actually nearest to.  The earlier pass took a minimum over symmetry images per residue,
so one peak appeared adjacent to every residue at once; those verdicts were an artefact.
"""
import os,sys; sys.path.insert(0,".")
os.environ.setdefault("KW","4")
import mix
from mix import *
import rotlib
import numpy as np, gemmi, pickle
from scipy.spatial import cKDTree
from scipy.ndimage import maximum_filter
BB={"N","CA","C","O","OXT"}
def resname_of(s):
    s=set(s)
    for nm,mk in (("TRP",{"NE1","CZ2"}),("TYR",{"OH","CZ"}),("PHE",{"CZ","CE1"}),("HIS",{"ND1","NE2","CD2"}),
                  ("ARG",{"NH1","NH2"}),("LYS",{"NZ"}),("MET",{"SD"}),("CYS",{"SG"}),("GLU",{"OE1","OE2"}),
                  ("GLN",{"NE2","OE1"}),("ASP",{"OD1","OD2"}),("ASN",{"ND2","OD1"}),("LEU",{"CD1","CD2"}),
                  ("ILE",{"CD1","CG1"}),("THR",{"OG1"}),("SER",{"OG"}),("VAL",{"CG1","CG2"}),("PRO",{"CD","CG"})):
        if mk<=s: return nm
    return "ALA" if s=={"N","CA","C","O","CB"} else ("GLY" if s<=BB else "?")
def rot_about(p,a,b,ang):
    k=(b-a)/np.linalg.norm(b-a); v=p-a; c,s=np.cos(ang),np.sin(ang)
    return a+v*c+np.cross(k,v)*s+k*np.dot(k,v)*(1-c)
if __name__=="__main__":
    R=pickle.load(open(OUT/"lig"/"ligmaps.pkl","rb"))
    X=R["X"]; GRP=R["grp"]; ids=list(R["ids"]); n=ids.index("UCSF-P0577")
    M=mix.prepmix(); H=M["hkl"].astype(np.int32); ph=M["phase"]; amp=np.sqrt(M["eps"]*M["Sig"])
    FR=np.array(CELL.frac.mat.tolist()); ORT=np.array(CELL.orth.mat.tolist())
    mk=lambda v: np.array(gemmi.ComplexAsuData(CELL,SG,H,(v*amp*ph).astype(np.complex64))
                          .transform_f_phi_to_map(sample_rate=3.),copy=True)
    nat=np.where(GRP=="native")[0]
    Mn=np.stack([mk(X[:,k]) for k in nat]); mu=Mn.mean(0)
    s0=Mn.std(0,ddof=1); sd=np.maximum(s0,np.percentile(s0,25))
    m=mk(X[:,n]); z=(m-mu)/sd; SH=np.array(m.shape)
    # one copy of the model, with symmetry neighbours, and a tree over ATOMS
    XALL=np.array([a[4] for a in AT],float)
    fx=(FR@XALL.T).T; P=[];I=[]
    for g in GO:
        q=((np.array(g.rot)/24@fx.T).T+np.array(g.tran)/24)%1.
        for s_ in np.ndindex(3,3,3):
            w=q+np.array(s_)-1; k=((w>-.15)&(w<1.15)).all(1); P.append(w[k]@ORT.T); I.append(np.where(k)[0])
    P=np.concatenate(P); I=np.concatenate(I); kd=cKDTree(P)
    a=np.abs(z); pk=np.argwhere((a==maximum_filter(a,5,mode="wrap"))&(a>6.0))
    v=z[tuple(pk.T)]; vm=(m/m.std())[tuple(pk.T)]; xyz=(pk/SH)@ORT.T
    # DEDUPLICATE by symmetry: keep one representative per orbit
    keep=[]; seen=[]
    for t in np.argsort(-np.abs(v)):
        f_=pk[t]/SH
        im=np.array([(np.array(q.rot)/24)@f_+np.array(q.tran)/24 for q in GO])
        if any((np.linalg.norm(((im-h_+.5)%1-.5)@ORT.T,axis=1)<1.5).any() for h_ in seen): continue
        seen.append(f_); keep.append(t)
        if len(keep)>=25: break
    print("UCSF-P0577  peaks above |z| 6 before dedup %d, distinct orbits kept %d"%(len(pk),len(keep)),flush=True)
    print("\n%-8s %-7s %-22s %-8s"%("z","map sd","nearest atom","distance"),flush=True)
    rows=[]
    for t in keep:
        d_,i_=kd.query(xyz[t]); at=AT[I[i_]]
        rows.append((float(v[t]),float(vm[t]),at[0],at[1],at[2],float(d_)))
        print("%+8.1f %+7.1f  %s%-4d %-6s %14.1f A"%(v[t],vm[t],at[0],at[1],at[2],d_),flush=True)
    # rotamer and peptide tests, only for the residue each peak is genuinely nearest to
    byres={}
    for i,at in enumerate(AT): byres.setdefault((at[0],at[1]),{})[at[2]]=(i,np.asarray(at[4],float))
    print("\nfor each POSITIVE peak, can a rotamer change or a peptide flip put an atom there?",flush=True)
    for (zz,mm,ch,num,an,dd) in rows:
        if zz<0: continue
        d=byres.get((ch,num));  rn=resname_of(d.keys())
        px=None
        for t in keep:
            d_,i_=kd.query(xyz[t]); at=AT[I[i_]]
            if abs(float(v[t])-zz)<1e-9: px=xyz[t]; break
        if px is None: continue
        res=[]
        if rn in rotlib.LIB:
            L=rotlib.LIB[rn]
            for rname,vv,f in rotlib.candidates(rn,d,keep=97.,maxn=8):
                Y={k:np.array(val[1],float) for k,val in d.items()}; ok=True
                for ai,ax in enumerate(L["axes"]):
                    if ai>=len(vv) or not all(q in Y for q in ax): ok=False; break
                    mv=rotlib.distal(d,ax)
                    if not mv: continue
                    cu=rotlib.dihe(*[Y[q] for q in ax]); dr=np.radians(vv[ai]-cu)
                    for q in mv: Y[q]=rot_about(Y[q],Y[ax[1]],Y[ax[2]],dr)
                if not ok: continue
                mvd=[q for q in Y if q not in BB and np.linalg.norm(Y[q]-d[q][1])>0.8]
                if not mvd: continue
                A2=np.array([Y[q] for q in mvd])
                im=np.array([(np.array(q.rot)/24)@(FR@px)+np.array(q.tran)/24 for q in GO])
                best=1e9; ba=None
                for h_ in im:
                    for sft in np.ndindex(3,3,3):
                        pp=(h_+np.array(sft)-1)@ORT.T
                        dm=np.linalg.norm(A2-pp,axis=1)
                        if dm.min()<best: best=float(dm.min()); ba=mvd[int(dm.argmin())]
                res.append((best,"rotamer %s (%.1f%%) atom %s"%(rname,f,ba)))
        nxt=byres.get((ch,num+1))
        if nxt and all(k in d for k in ("CA","O")) and "CA" in nxt and "N" in nxt:
            A1,A2_=d["CA"][1],nxt["CA"][1]
            F2=np.array([rot_about(np.asarray(d["O"][1],float),A1,A2_,np.pi),
                         rot_about(np.asarray(nxt["N"][1],float),A1,A2_,np.pi)])
            im=np.array([(np.array(q.rot)/24)@(FR@px)+np.array(q.tran)/24 for q in GO])
            best=1e9; ba=None
            for h_ in im:
                for sft in np.ndindex(3,3,3):
                    pp=(h_+np.array(sft)-1)@ORT.T
                    dm=np.linalg.norm(F2-pp,axis=1)
                    if dm.min()<best: best=float(dm.min()); ba=["O flipped","N+1 flipped"][int(dm.argmin())]
            res.append((best,"peptide flip %d-%d, %s"%(num,num+1,ba)))
        res.sort()
        tag="  <-- geometry matches" if res and res[0][0]<1.5 else ""
        print("  %+6.1f z at %s%d %s (%s, %.1f A): %s%s"
              %(zz,ch,num,an,rn,dd,(("%.1f A to %s"%res[0]) if res else "no test available"),tag),flush=True)
