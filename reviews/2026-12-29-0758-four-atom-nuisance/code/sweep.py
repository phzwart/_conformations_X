"""Where the separation holds and where it fails.

Two things decide it: how large the real motion is beside the nuisances, and whether the motion lies
in the basis at all.  A motion outside the basis cannot be found by construction, which is the
limitation worth stating rather than discovering later.
"""
import sys; sys.path.insert(0,".")
import nuis
from nuis import *
import numpy as np, importlib

def run(shear_sd,cell_sd=None,bvar=None,out_of_basis=False,seed=0):
    nuis.SHEAR_SD=shear_sd
    if cell_sd is not None: nuis.CELL_SD=cell_sd
    if bvar is not None: nuis.BVAR_SD=bvar
    if out_of_basis:
        # a motion the displacement basis cannot represent: move one atom along its own diagonal only,
        # orthogonalised against every mode the basis holds
        basis=np.column_stack(toy.INTERNAL+[toy.ROT])
        v=np.zeros(8); v[0]=1.0; v[1]=-1.0
        v=v-basis@np.linalg.lstsq(basis,v,rcond=None)[0]
        nuis.SHEAR_orig=toy.SHEAR; toy.SHEAR=v/np.linalg.norm(v)
    D=build(seed); R=recover(D)
    basis=np.column_stack(toy.INTERNAL+[toy.ROT])
    sb=np.linalg.lstsq(basis,toy.SHEAR,rcond=None)[0]
    n=np.linalg.norm(sb); sb=sb/max(n,1e-12)
    cs=lambda a,b:float(abs(np.asarray(a).ravel()@np.asarray(b).ravel())/
                        (np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
    o=dict(shear=shear_sd,cell=nuis.CELL_SD,bvar=nuis.BVAR_SD,
           cos=cs(R["disp_mode"],sb) if n>1e-8 else float("nan"),
           r_disp=abs(np.corrcoef(R["disp_amp"],D["a"])[0,1]),
           r_ppca=abs(np.corrcoef(R["ppca_amp"],D["a"])[0,1]),
           r_ppca_B=abs(np.corrcoef(R["ppca_amp"],D["dB"])[0,1]),
           in_basis=float(n))
    if out_of_basis: toy.SHEAR=nuis.SHEAR_orig
    return o

print("motion inside the basis, shrinking against fixed nuisances (cell sd 0.012, B sd 1.5)")
print("%-9s %7s %9s %9s %9s"%("shear A","cosine","r disp","r ppca","r ppca-B"))
for s in (0.120,0.060,0.030,0.015,0.008,0.004,0.002):
    o=run(s,cell_sd=0.012,bvar=1.5)
    print("%-9.3f %7.3f %9.3f %9.3f %9.3f"%(o["shear"],o["cos"],o["r_disp"],o["r_ppca"],o["r_ppca_B"]),flush=True)

print("\nmotion fixed at 0.030 A, nuisances growing")
print("%-9s %7s %9s %9s %9s"%("cell sd","cosine","r disp","r ppca","r ppca-B"))
for c in (0.004,0.012,0.030,0.060,0.120):
    o=run(0.030,cell_sd=c,bvar=1.5)
    print("%-9.3f %7.3f %9.3f %9.3f %9.3f"%(c,o["cos"],o["r_disp"],o["r_ppca"],o["r_ppca_B"]),flush=True)

print("\nmotion the basis cannot represent (orthogonal to every mode it holds)")
o=run(0.060,cell_sd=0.012,bvar=1.5,out_of_basis=True)
print("   the planted motion's length inside the basis: %.2e"%o["in_basis"],flush=True)
print("   r of the basis amplitude with the true motion: %.3f"%o["r_disp"],flush=True)
print("   r of unrestricted PPCA with the true motion:   %.3f"%o["r_ppca"],flush=True)
