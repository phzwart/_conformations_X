import sys; sys.path.insert(0,".")
from nuis import *
import numpy as np
D=build(0)
print("crystals %d, reflections %d, cell sd %.3f, shear sd %.3f A"%(NC,D["nref"],CELL_SD,SHEAR_SD),flush=True)
R=recover(D)
basis=np.column_stack(toy.INTERNAL+[toy.ROT])
shear_in_basis=np.linalg.lstsq(basis,toy.SHEAR,rcond=None)[0]
shear_in_basis/=np.linalg.norm(shear_in_basis)
def cs(a,b): a=np.asarray(a).ravel();b=np.asarray(b).ravel();return float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)))
print("\nvariance shares, leading four")
print("   unrestricted PPCA : %s"%np.round(R["ppca_var"],3).tolist(),flush=True)
print("   displacement basis: %s"%np.round(R["disp_var"],3).tolist(),flush=True)
print("\ndoes the leading direction find the true shear?")
print("   displacement basis, cosine of its leading mode with the true shear: %.3f"%cs(R["disp_mode"],shear_in_basis),flush=True)
print("\ndoes the recovered amplitude track the true motion?")
for nm,k in (("unrestricted PPCA","ppca_amp"),("displacement basis","disp_amp")):
    r_a=abs(np.corrcoef(R[k],D["a"])[0,1]); r_e=abs(np.corrcoef(R[k],D["eps"])[0,1])
    r_k=abs(np.corrcoef(R[k],np.log(D["ks"]))[0,1]); r_b=abs(np.corrcoef(R[k],D["dB"])[0,1])
    print("   %-20s  r with motion %.3f | cell %.3f | scale %.3f | B %.3f"%(nm,r_a,r_e,r_k,r_b),flush=True)
