import sys,time; sys.path.insert(0,".")
from eng import *
import numpy as np
t0=time.time()
m=build(); print("model: %d atoms, %d types %s, %d symops, cell %.2f %.2f %.2f"%(
    m.n_scatterers,len(ELS),ELS,m.n_sym,m.unit_cell[0],m.unit_cell[1],m.unit_cell[2]),flush=True)
sub=slice(0,4000)
H=np.asarray(Hf[sub],np.int64)
d=1/np.sqrt(np.maximum((1/np.r_[L["dref"],M["dref"]][sub]**2),1e-9)); dmin=float(d.min())
print("reflections %d, d_min %.2f A  (%.0fs)"%(len(H),dmin,time.time()-t0),flush=True)
e=engine(m,H,d_min=dmin*0.95); print("engine built %.0fs; grid %s"%(time.time()-t0,getattr(e,"n_real",None)),flush=True)
F=e.f_calc_numpy(); print("f_calc done %.0fs"%(time.time()-t0),flush=True)
# the series' own model value on the same reflections, from low1.column
el=[a[3] for a in AT]; B=np.array([float(a[5]) for a in AT])
ser=column(el,X0_,B)
eng_=(F*np.conj(ph[sub])/fs[sub]).real
k=np.polyfit(eng_,ser[sub],1)
print("\nengine against the series' own column():")
print("  correlation %.6f   slope %.6f   intercept %.3g"%(np.corrcoef(eng_,ser[sub])[0,1],k[0],k[1]))
print("  rms relative difference after scaling %.3e"%(np.std(ser[sub]-k[0]*eng_-k[1])/np.std(ser[sub])))
