"""Alternates from the rotamer library, refined into the apo ensemble, occupancy per crystal."""
import sys; sys.path.insert(0,".")
import low1; from low1 import *
import rotlib; from rotlib import LIB,distal,candidates,chis
from scipy.spatial.transform import Rotation as Rot
from scipy.optimize import minimize
import gemmi,pickle,time

def resid34(B):
    f=LO/"apo_resid.pkl"
    if f.exists(): return pickle.load(open(f,"rb"))
    R={}
    for n in range(34):
        _,r=residuals(B,n,B["P"][n],dict(np.load(DA/("K%02d.npz"%n)))); R[n]=r["density"].astype(np.float32)
        if n%8==0: print("   residual, crystal",n,flush=True)
    pickle.dump(R,open(f,"wb"),protocol=4); return R

def resmodel():
    st=gemmi.read_structure(str(mac.REFP)); st.remove_alternative_conformations(); st.remove_hydrogens()
    o={}
    for ch in st[0]:
        for r in ch:
            if r.name not in LIB: continue
            d={a.name:(a.element.name,np.array(a.pos.tolist()),a.b_iso) for a in r}
            if all(x in d for x in LIB[r.name]["axes"][0]): o[(ch.name,r.seqid.num)]=(r.name,d)
    return o

def setchi(nm,d,target):
    x={n:v[1].copy() for n,v in d.items()}; L=LIB[nm]
    for i,ax in enumerate(L["axes"][:len(target)]):
        if not all(n in x for n in ax): break
        cur=rotlib.dihe(*[x[n] for n in ax]); b,c=x[ax[1]],x[ax[2]]
        u=(c-b)/np.linalg.norm(c-b); M=Rot.from_rotvec(np.deg2rad(target[i]-cur)*u).as_matrix()
        for n in distal(d,ax):
            if n in x: x[n]=(x[n]-c)@M.T+c
    return x

def pcol(d,x,names):
    el=[d[n][0] for n in names]; Bv=np.array([d[n][2] for n in names])
    return column(el,np.array([x[n] for n in names]),Bv)-column(el,np.array([d[n][1] for n in names]),Bv)

def go(out="rsr_apo.pkl",wlib=1.2e-3,lim=None):
    B=base(); R=resid34(B); RES=resmodel()
    mp=gm(np.mean([R[n] for n in range(34)],0))          # the ensemble's own map, states refined here
    print("ensemble map sigma %.4f; residues %d"%(mp.std(),len(RES)),flush=True)
    keys=sorted(RES)[:lim] if lim else sorted(RES); o={}; t0=time.time()
    for ki,k in enumerate(keys):
        nm,d=RES[k]
        for rn,v,fq in candidates(nm,d):
            def neg(t):
                x=setchi(nm,d,list(t)); mv=[n for n in x if np.linalg.norm(x[n]-d[n][1])>.25]
                if not mv: return 1e3
                pen=wlib*float(np.sum((1-np.cos(np.deg2rad(np.asarray(t)-np.asarray(v))))*2))*90**2
                return -float(at(mp,np.array([x[n] for n in mv])).mean())+pen
            r=minimize(neg,np.asarray(v,float),method="Nelder-Mead",
                       options=dict(maxiter=50*len(v),xatol=2.,fatol=1e-5))
            x=setchi(nm,d,list(r.x)); mv=sorted(n for n in x if np.linalg.norm(x[n]-d[n][1])>.25)
            if not mv: continue
            c=pcol(d,x,mv); den=float(c@c)
            if den<1e-9: continue
            f=np.array([float(c@R[n])/den for n in range(34)])
            o[(k[0],k[1],nm,rn)]=dict(occ=f,chi0=list(v),chi=list(np.asarray(r.x)),freq=fq,
                                      shift=float(max(np.linalg.norm(x[n]-d[n][1]) for n in mv)),nat=len(mv))
        if ki%25==0: print("  %d/%d %s%d %s  %.0fs"%(ki,len(keys),k[0],k[1],nm,time.time()-t0),flush=True)
    pickle.dump(o,open(LO/out,"wb"),protocol=4); print("saved",len(o),"refined candidate states",flush=True)
