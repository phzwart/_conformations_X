"""The per-atom tier runs on phridge's FFT structure-factor engine.

The series' own derivatives are direct sums projected straight onto the field basis, which is cheap
only because the per-atom Jacobian is never formed.  Per-atom freedom needs the gradient itself, so
it comes from the engine: Ten Eyck sampling, torch.fft, Agarwal first derivatives and Gauss-Newton
curvature.  Built here for one crystal and checked against the series' own model values.
"""
import sys; sys.path.insert(0,".")
import low1; from low1 import *
import numpy as np, gemmi
from phridge.sfcalc.engine.engine import EngineParams, ScatteringModel, StructureFactorEngine
from phridge.contrib.multixtal.structure import model_with_cell

ELS=sorted({a[3] for a in AT})
TI=np.array([ELS.index(a[3]) for a in AT],np.int64)
_it=[gemmi.Element(e).it92 for e in ELS]
GA=np.array([list(c.a) for c in _it],float); GB=np.array([list(c.b) for c in _it],float)
GC=np.array([c.c for c in _it],float)
ROT=np.array([np.array(g.rot)/24 for g in GO],float)
TRN=np.array([np.array(g.tran)/24 for g in GO],float)
BISO=np.array([float(a[5]) for a in AT]); OCC=np.array([float(a[6]) for a in AT])
U_ISO=BISO/(8*np.pi**2)

def build(x_cart=None,cell=None):
    """a ScatteringModel for the reference pose, or for given cartesian positions and cell"""
    c=CELL if cell is None else gemmi.UnitCell(*cell)
    O=np.array(c.frac.mat.tolist())
    X=X0_ if x_cart is None else np.asarray(x_cart,float)
    sf=X@O.T
    return ScatteringModel(unit_cell=(c.a,c.b,c.c,c.alpha,c.beta,c.gamma),
        sites_frac=sf, occupancy=OCC, u_iso=U_ISO, u_star=np.zeros((len(X),6)),
        anisotropic=np.zeros(len(X),bool), fp=np.zeros(len(X)), fdp=np.zeros(len(X)),
        type_index=TI, gauss_a=GA, gauss_b=GB, gauss_c=GC, rot=ROT, trans=TRN)

def engine(m,hkl,d_min=1.5):
    return StructureFactorEngine(m,np.asarray(hkl,np.int64).reshape(-1,3),
                                 EngineParams(d_min=float(d_min),dtype="float64"),device="cpu")
