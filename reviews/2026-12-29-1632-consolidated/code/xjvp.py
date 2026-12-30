"""Derivative columns from phridge's FFT engine instead of direct summation.

iw.jac builds J by summing over 2542 atoms for every reflection and every basis column.
The engine's jvp gives d(F)/d(coefficient) for one basis direction in a single FFT pass,
so the cost per crystal is one pass per column rather than one sum per atom per column.

Only the projected basis is needed for the ligand work: 6 rigid + 6 stretch per copy and the
4 shared warp fields = 28 columns, not the full 474 Sobol columns.

GATE: for a DMSO crystal the direct columns already exist, so the FFT route is checked
against them before it is trusted for anything else.
"""
import os,sys; sys.path.insert(0,".")
os.environ.setdefault("KW","4")
import nodens as nd
from nodens import *
import numpy as np, gemmi, pickle, json, time
from phridge.sfcalc.engine.engine import EngineParams, ScatteringModel, StructureFactorEngine

ELS=sorted({a[3] for a in AT}); TI=np.array([ELS.index(a[3]) for a in AT],np.int64)
_it=[gemmi.Element(e).it92 for e in ELS]
GA=np.array([list(c.a) for c in _it],float); GB=np.array([list(c.b) for c in _it],float)
GC=np.array([c.c for c in _it],float)
ROT=np.array([np.array(g.rot)/24 for g in GO],float); TRN=np.array([np.array(g.tran)/24 for g in GO],float)
OCC=np.array([float(a[6]) for a in AT]); U_ISO=np.array([float(a[5]) for a in AT])/(8*np.pi**2)
XREF=np.array([a[4] for a in AT],float)

def projected_basis():
    """[rigid, stretch, 4 warp fields] as per-atom displacements in the reference frame"""
    FIT=pickle.load(open(nd.DN/"nodens_all.pkl","rb")); F=FIT["F"]
    B,lab=nd.lr.fields(0)
    cols=[np.asarray(B[:,F.fx],float), np.asarray(B[:,F.wi],float)@np.asarray(F.V,float)]
    P=np.concatenate(cols,1)
    names=[("%s"%lab[i][0],int(lab[i][1])) for i in F.fx]+[("warp%d"%(k+1),-1) for k in range(F.V.shape[1])]
    return P,names,F

def place_model(ident):
    """the reference model placed into one crystal's cell and pose"""
    cell,P=place(ident)
    zc=np.load(OUT/"stage1"/(ident+".npz"))["cell"]
    c=gemmi.UnitCell(*zc); O=np.array(c.frac.mat.tolist())
    X=np.zeros_like(XREF); Rms={}
    for ci,ch in enumerate("AB"):
        Rm,mx,my,_=P[ch]; m=np.where(AC==ci)[0]
        X[m]=(XREF[m]-mx)@Rm.T+my; Rms[ci]=Rm
    return c,O,X,Rms

def columns(ident,Pb,d_min=2.5*0.95,gf=1/4.,qf=100.):
    """one jvp per basis column; returns (nrefl, ncols) in the series' normalisation"""
    M=prep(); H=np.asarray(M["hkl"],np.int64)
    u=np.conj(M["phase"])/np.sqrt(M["eps"]*M["Sig"])
    c,O,X,Rms=place_model(ident)
    m=ScatteringModel(unit_cell=(c.a,c.b,c.c,c.alpha,c.beta,c.gamma),
        sites_frac=X@O.T, occupancy=OCC, u_iso=U_ISO, u_star=np.zeros((len(X),6)),
        anisotropic=np.zeros(len(X),bool), fp=np.zeros(len(X)), fdp=np.zeros(len(X)),
        type_index=TI, gauss_a=GA, gauss_b=GB, gauss_c=GC, rot=ROT, trans=TRN)
    e=StructureFactorEngine(m,H.reshape(-1,3),
        EngineParams(d_min=float(d_min),dtype="float64",grid_resolution_factor=gf,
                     quality_factor=qf,wing_cutoff=1e-6),device="cpu")
    pars=e.tensors(requires_grad=True)
    z=np.zeros(len(X)); z6=np.zeros((len(X),6))
    out=np.zeros((len(H),Pb.shape[1]),np.float32)
    for k in range(Pb.shape[1]):
        d=Pb[:,k].reshape(-1,3)                       # reference-frame cartesian per atom
        t=np.zeros_like(d)
        for ci in (0,1):
            mm=np.where(AC==ci)[0]
            t[mm]=(d[mm]@Rms[ci].T)@O.T               # -> fractional in this crystal
        _,df=e.jvp((t,z,z,z6,z,z),params=pars)
        out[:,k]=(df.numpy()*u).real.astype(np.float32)
    return out

if __name__=="__main__":
    t0=time.time()
    Pb,names,F=projected_basis()
    print("projected basis: %d columns  %s"%(Pb.shape[1],[n[0] for n in names[:3]]+["..."]),flush=True)
    # GATE: compare against the existing direct-summation columns for DMSO crystal 0
    nq=0; ident=IDS[nq]
    Jd=np.load(nd.D4/("J0_%02d.npy"%nq))
    B,lab=nd.lr.fields(0)
    sel=np.r_[F.fx,F.wi]
    # direct columns projected the same way: [J[:,fx], J[:,wi] @ V]
    Jp=np.c_[Jd[:,F.fx], Jd[:,F.wi].astype(float)@np.asarray(F.V,float)]
    Je=columns(ident,Pb)
    print("\nGATE on %s: FFT columns vs direct columns"%ident,flush=True)
    print("%-12s %10s %10s %12s"%("column","corr","slope","rms rel"),flush=True)
    for k in range(Pb.shape[1]):
        a=Jp[:,k].astype(float); b=Je[:,k].astype(float)
        if np.std(a)<1e-20 or np.std(b)<1e-20: print("%-12s %10s"%(names[k][0],"zero")); continue
        r=float(np.corrcoef(a,b)[0,1]); s=float(np.polyfit(b,a,1)[0])
        rr=float(np.std(a-s*b)/np.std(a))
        print("%-12s %10.6f %10.5f %12.3e"%("%s%s"%(names[k][0],"" if names[k][1]<0 else "AB"[names[k][1]]),r,s,rr),flush=True)
    print("\ngate took %.0fs"%(time.time()-t0),flush=True)
