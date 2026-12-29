"""Alternate conformations from a rotamer library, settled into the density by real-space refinement.

Design: the states are shared across the apo ensemble and the occupancies are per crystal, the same
shape as the warp fields.  So each candidate rotamer is refined once, against the ensemble's mean
residual, and only then does each crystal get an occupancy.  That keeps the search small enough for
the permutation null to pass real signal.

Geometry: chi angles are set by rotating the model's own side chain about its own chi axes, so the
refined state keeps the deposited bond lengths and angles and no ideal-geometry table is needed.
"""
import sys; sys.path.insert(0,".")
import low1; from low1 import *
from scipy.spatial.transform import Rotation as Rot
from scipy.optimize import minimize

CHI={"ARG":[("N","CA","CB","CG"),("CA","CB","CG","CD"),("CB","CG","CD","NE"),("CG","CD","NE","CZ")],
     "LYS":[("N","CA","CB","CG"),("CA","CB","CG","CD"),("CB","CG","CD","CE"),("CG","CD","CE","NZ")],
     "GLU":[("N","CA","CB","CG"),("CA","CB","CG","CD"),("CB","CG","CD","OE1")],
     "GLN":[("N","CA","CB","CG"),("CA","CB","CG","CD"),("CB","CG","CD","OE1")],
     "MET":[("N","CA","CB","CG"),("CA","CB","CG","SD"),("CB","CG","SD","CE")],
     "ASP":[("N","CA","CB","CG"),("CA","CB","CG","OD1")],
     "ASN":[("N","CA","CB","CG"),("CA","CB","CG","OD1")],
     "HIS":[("N","CA","CB","CG"),("CA","CB","CG","ND1")],
     "PHE":[("N","CA","CB","CG"),("CA","CB","CG","CD1")],
     "TYR":[("N","CA","CB","CG"),("CA","CB","CG","CD1")],
     "TRP":[("N","CA","CB","CG"),("CA","CB","CG","CD1")],
     "LEU":[("N","CA","CB","CG"),("CA","CB","CG","CD1")],
     "ILE":[("N","CA","CB","CG1"),("CA","CB","CG1","CD1")],
     "SER":[("N","CA","CB","OG")],"THR":[("N","CA","CB","OG1")],
     "CYS":[("N","CA","CB","SG")],"VAL":[("N","CA","CB","CG1")]}
# atoms distal to each chi axis, i.e. the ones that move when that chi turns
DIST={"ARG":[["CG","CD","NE","CZ","NH1","NH2"],["CD","NE","CZ","NH1","NH2"],["NE","CZ","NH1","NH2"],["CZ","NH1","NH2"]],
      "LYS":[["CG","CD","CE","NZ"],["CD","CE","NZ"],["CE","NZ"],["NZ"]],
      "GLU":[["CG","CD","OE1","OE2"],["CD","OE1","OE2"],["OE1","OE2"]],
      "GLN":[["CG","CD","OE1","NE2"],["CD","OE1","NE2"],["OE1","NE2"]],
      "MET":[["CG","SD","CE"],["SD","CE"],["CE"]],
      "ASP":[["CG","OD1","OD2"],["OD1","OD2"]],"ASN":[["CG","OD1","ND2"],["OD1","ND2"]],
      "HIS":[["CG","ND1","CD2","CE1","NE2"],["ND1","CD2","CE1","NE2"]],
      "PHE":[["CG","CD1","CD2","CE1","CE2","CZ"],["CD1","CD2","CE1","CE2","CZ"]],
      "TYR":[["CG","CD1","CD2","CE1","CE2","CZ","OH"],["CD1","CD2","CE1","CE2","CZ","OH"]],
      "TRP":[["CG","CD1","CD2","NE1","CE2","CE3","CZ2","CZ3","CH2"],["CD1","CD2","NE1","CE2","CE3","CZ2","CZ3","CH2"]],
      "LEU":[["CG","CD1","CD2"],["CD1","CD2"]],"ILE":[["CG1","CG2","CD1"],["CD1"]],
      "SER":[["OG"]],"THR":[["OG1","CG2"]],"CYS":[["SG"]],"VAL":[["CG1","CG2"]]}

def dihe(a,b,c,d):
    b0,b1,b2=a-b,c-b,d-c; b1=b1/np.linalg.norm(b1)
    v=b0-np.dot(b0,b1)*b1; w=b2-np.dot(b2,b1)*b1
    return np.degrees(np.arctan2(np.dot(np.cross(b1,v),w),np.dot(v,w)))

def chis(nm,d):
    return [dihe(*[d[n][1] for n in ax]) for ax in CHI[nm] if all(n in d for n in ax)]

def place(nm,d,target):
    """set the side chain to the target chi angles by turning the model's own atoms"""
    x={n:v[1].copy() for n,v in d.items()}
    for i,ax in enumerate(CHI[nm][:len(target)]):
        if not all(n in x for n in ax): break
        cur=dihe(*[x[n] for n in ax]); b,c=x[ax[1]],x[ax[2]]
        u=(c-b)/np.linalg.norm(c-b); M=Rot.from_rotvec(np.deg2rad(target[i]-cur)*u).as_matrix()
        for n in DIST[nm][i]:
            if n in x: x[n]=(x[n]-c)@M.T+c
    return x

def moved(nm,d,x,tol=.25):
    """atoms the new state actually shifts"""
    return [n for n in d if n in x and np.linalg.norm(x[n]-d[n][1])>tol]

def paircol(d,x,names):
    el=[d[n][0] for n in names]; B=np.array([d[n][2] for n in names])
    return column(el,np.array([x[n] for n in names]),B)-column(el,np.array([d[n][1] for n in names]),B)

def refine(nm,d,start,mp,wlib=0.004,maxit=60):
    """settle the chi angles into the ensemble map; the restraint keeps them near the library value"""
    nc=min(len(start),len(CHI[nm]))
    def neg(t):
        x=place(nm,d,list(t)); nmv=moved(nm,d,x)
        if not nmv: return 1e3
        dens=at(mp,np.array([x[n] for n in nmv])).mean()
        pen=wlib*float(np.sum((1-np.cos(np.deg2rad(np.asarray(t)-np.asarray(start[:nc]))))*2)*90**2)
        return -dens+pen
    r=minimize(neg,np.asarray(start[:nc],float),method="Nelder-Mead",
               options=dict(maxiter=maxit*nc,xatol=2.,fatol=1e-4))
    return list(r.x),-float(r.fun)
