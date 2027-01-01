"""Derivative columns for every crystal, by central differences on phridge's f_calc.

jvp is correct but costs 15 GB and 15 s per column: its double-backward retains the whole
FFT graph.  Differencing f_calc twice needs no graph -- 0.95 GB flat, 0.9 s per column, and it
reproduces the existing direct-summation columns at corr 0.999998, slope 0.9993.

Only the projected basis is built: 6 rigid + 6 stretch per copy and the 4 shared warp fields,
28 columns, which is all the ligand work needs.
"""
import os,sys,gc,json,time; sys.path.insert(0,".")
os.environ.setdefault("KW","4")
import xjvp
from xjvp import *
import numpy as np, gemmi, pickle
from phridge.sfcalc.engine.engine import EngineParams, StructureFactorEngine, ScatteringModel

GF=1/3.5; QF=100.; EPS=1e-4
OUTD=OUT/"xcols"; OUTD.mkdir(exist_ok=True)

def build_one(ident,Pb,M,H,u):
    c,O,X,Rms=xjvp.place_model(ident)
    def mdl(Xc):
        return ScatteringModel(unit_cell=(c.a,c.b,c.c,c.alpha,c.beta,c.gamma),
            sites_frac=Xc@O.T, occupancy=xjvp.OCC, u_iso=xjvp.U_ISO, u_star=np.zeros((len(X),6)),
            anisotropic=np.zeros(len(X),bool), fp=np.zeros(len(X)), fdp=np.zeros(len(X)),
            type_index=xjvp.TI, gauss_a=xjvp.GA, gauss_b=xjvp.GB, gauss_c=xjvp.GC,
            rot=xjvp.ROT, trans=xjvp.TRN)
    ep=EngineParams(d_min=2.5*0.95,dtype="float64",grid_resolution_factor=GF,
                    quality_factor=QF,wing_cutoff=1e-6)
    J=np.zeros((len(H),Pb.shape[1]),np.float32)
    for k in range(Pb.shape[1]):
        d=Pb[:,k].reshape(-1,3); t=np.zeros_like(d)
        for ci in (0,1):
            mm=np.where(AC==ci)[0]; t[mm]=d[mm]@Rms[ci].T     # reference -> crystal cartesian
        sc=EPS/max(np.abs(t).max(),1e-30)
        e1=StructureFactorEngine(mdl(X+sc*t),H,ep,device="cpu"); F1=e1.f_calc_numpy()
        e2=StructureFactorEngine(mdl(X-sc*t),H,ep,device="cpu"); F2=e2.f_calc_numpy()
        J[:,k]=((F1-F2)/(2*sc)*u).real.astype(np.float32)
        del e1,e2,F1,F2
        if k%8==7: gc.collect()
    return J

if __name__=="__main__":
    t0=time.time()
    Pb,names,F=xjvp.projected_basis()
    M=prep(); H=np.asarray(M["hkl"],np.int64).reshape(-1,3)
    u=np.conj(M["phase"])/np.sqrt(M["eps"]*M["Sig"])
    allids=json.loads((HERE/"ids_mix.json").read_text())
    dmso=set(IDS)
    todo=[d for d in allids if d not in dmso]
    print("basis %s | 62 total, %d DMSO already done, %d to build"%(Pb.shape,len(dmso),len(todo)),flush=True)
    np.save(OUTD/"basis.npy",Pb); pickle.dump(names,open(OUTD/"names.pkl","wb"))
    done=0
    for d in todo:
        f=OUTD/("J_%s.npy"%d)
        if f.exists(): done+=1; continue
        if not (OUT/"stage1"/(d+".npz")).exists():
            print("  %-14s NO staged data, skipped"%d,flush=True); continue
        try:
            J=build_one(d,Pb,M,H,u); np.save(f,J); done+=1
            print("  %-14s done  %6.1fs elapsed  (%d/%d)"%(d,time.time()-t0,done,len(todo)),flush=True)
        except Exception as ex:
            import traceback; print("  %-14s FAILED %s"%(d,traceback.format_exc()[-400:]),flush=True)
        gc.collect()
    print("built %d of %d in %.0fs"%(done,len(todo),time.time()-t0),flush=True)
