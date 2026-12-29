"""How fine the engine's grid has to be before its own error sits under the effect we measure."""
import sys,time; sys.path.insert(0,".")
from eng import *
import numpy as np
from phridge.sfcalc.engine.engine import EngineParams, StructureFactorEngine
m=build(); sub=slice(0,4000); H=np.asarray(Hf[sub],np.int64)
el=[a[3] for a in AT]; Bv=np.array([float(a[5]) for a in AT])
exact=column(el,X0_,Bv)[sub]                      # direct summation, the reference
print("%-10s %-8s %-14s %12s %12s"%("grid f","quality","grid","rms rel diff","seconds"),flush=True)
for gf,qf in ((1/3.,100.),(1/4.,100.),(1/5.,100.),(1/5.,500.),(1/6.,500.),(1/8.,1000.)):
    t0=time.time()
    e=StructureFactorEngine(m,H,EngineParams(d_min=2.5*0.95,dtype="float64",
        grid_resolution_factor=gf,quality_factor=qf,wing_cutoff=1e-6),device="cpu")
    F=e.f_calc_numpy(); v=(F*np.conj(ph[sub])/fs[sub]).real
    k=np.polyfit(v,exact,1); r=np.std(exact-k[0]*v-k[1])/np.std(exact)
    print("%-10.4f %-8.0f %-14s %12.3e %12.1f"%(gf,qf,str(getattr(e,"n_real",None)),r,time.time()-t0),flush=True)
