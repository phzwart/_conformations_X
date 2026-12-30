
import sys; sys.path.insert(0,".")
import numpy as np, pickle
from urea import svec
from ureago import X0, CELL, H, derivs
from ureares import Iof, rigid_basis, shares, iso95, REF_OFF, synth
DCUT=2.2; NSET=1000
S=svec(H); dsp=1.0/np.linalg.norm(S,axis=1); MASK=dsp>=DCUT; nref=int(MASK.sum())
Rg=rigid_basis(X0); Pr=np.eye(8)-Rg@Rg.T
def num_jac(f,eps=1e-6):
    b=f(X0); J=np.zeros((len(b),8))
    for c in range(8):
        d=np.zeros(8); d[c]=eps
        J[:,c]=(f((X0.ravel()+d).reshape(4,2))-f((X0.ravel()-d).reshape(4,2)))/(2*eps)
    return J
BONDS=[(0,1),(0,2),(0,3)]; ANG=[(1,0,2),(1,0,3),(2,0,3)]
def bl(X): return np.array([np.linalg.norm(X[i]-X[j]) for i,j in BONDS])
def ang(X):
    o=[]
    for i,c,j in ANG:
        u=X[i]-X[c]; v=X[j]-X[c]
        o.append(np.degrees(np.arccos(np.clip(u@v/(np.linalg.norm(u)*np.linalg.norm(v)),-1,1))))
    return np.array(o)
JB,JA=num_jac(bl),num_jac(ang)
HR=(JB/0.02).T@(JB/0.02)+(JA/2.0).T@(JA/2.0)
ev,V=np.linalg.eigh(Pr@HR@Pr); keep=np.argsort(ev)[3:]; o=np.argsort(ev[keep])
W=V[:,keep[o]]; ROCK=W[:,1]
V0=pickle.load(open("blend_design.pkl","rb"))["V0"]
rms_of=lambda v: float(np.sqrt((v.reshape(4,2)**2).sum(1).mean()))
I0=Iof(X0); s=I0[MASK].mean()/3.0
def at_atoms(g,mp):
    "map value at each atom, and the peak just off it along the displacement"
    out=[]
    for k in range(4):
        i=int(np.argmin(np.abs(g-X0[k,1]))); j=int(np.argmin(np.abs(g-X0[k,0])))
        out.append(mp[i,j])
    return np.array(out)
def analytic(disp,Xr):
    "the exact first-order difference map for a displacement, phased on the reference"
    full=np.zeros(len(H),dtype=complex)
    JI,_=derivs(CELL)
    d=(JI@disp)                       # change in intensity
    full_r=np.zeros(len(H)); full_r[MASK]=(d/s)[MASK]
    return synth(full_r,Xr)
rng=np.random.default_rng(2000); Xr=X0+rng.normal(0,REF_OFF,(4,2))
print("%-26s | %-32s | %s"%("map","value at C, O, N1, N2","peak |value| in the box"))
for tag,disp in (("planted blend (sym stretch)",V0),("rock, for comparison",ROCK)):
    g,mp=analytic(disp/rms_of(disp)*0.10,Xr)
    v=at_atoms(g,mp); pk=float(np.abs(mp).max())
    print("%-26s | %-32s | %.3f   ratio at-atom/peak %.2f"%(
        tag,np.round(v,3).tolist(),pk,float(np.abs(v).max()/pk)))
# the observed leading component from the planted run
D=pickle.load(open("map_components.pkl","rb"))
g2=D["grid"]; mp2=D["0.10"]["maps"][0]
v2=at_atoms(g2,mp2); pk2=float(np.abs(mp2).max())
print("%-26s | %-32s | %.3f   ratio at-atom/peak %.2f"%(
    "observed component 1",np.round(v2,3).tolist(),pk2,float(np.abs(v2).max()/pk2)))
mpn=D["0.00"]["maps"][0]; vn=at_atoms(D["grid"],mpn)
print("%-26s | %-32s | %.3f   ratio at-atom/peak %.2f"%(
    "observed null component 1",np.round(vn,3).tolist(),float(np.abs(mpn).max()),
    float(np.abs(vn).max()/np.abs(mpn).max())))
print("\nA displacement puts a node at the atom, so the ratio should be near 0;")
print("a scale or B change puts an extremum there, so the ratio should be near 1.")
