"""Urea, heavy atoms only, 2D, placed so no symmetry is shared with the lattice.

Urea is planar, so 2D is faithful.  Four heavy atoms (C, O, N, N) keep the four-atom size while
being real chemistry.  A central carbon with three substituents is no parallelogram, so there is no
pseudo-translation and no systematic absence, and it is not centrosymmetric, so phases are free.

Urea's own mirror, through the C=O and swapping the nitrogens, SHOULD exist -- the two planted modes
are built from its two parity families.  What must not exist is any symmetry shared with the
LATTICE.  Three defences, all verified numerically: a generic orientation, an oblique cell with no
simple axis ratio, and a general position for the centroid.

Geometry: C=O 1.243 A, C-N 1.335 A, O-C-N 121.5 deg, N-C-N 117.0 deg; 2*121.5+117 = 360, planar.
The heavy-atom skeleton is rigid (no rotatable bond), so the internal modes are deformations:
  mode 1, symmetric   -- breathing: both N inward, O outward
  mode 2, antisymmetric -- rocking: one C-N stretches while the other compresses
and the two-state case is the amide flip, O exchanged with a nitrogen.
"""
import sys; sys.path.insert(0,".")
import numpy as np

CO=1.243; CN=1.335; A_OCN=121.5; A_NCN=117.0
NAMES=["C","O","N1","N2"]; ZEL=np.array([6.,8.,7.,7.])
VDW=np.array([1.70,1.52,1.55,1.55])
ORIENT=31.7                      # generic: not 0, 30, 45, 60, 90
CELL=(6.10,7.00,99.4)            # a, b, gamma ; a/b = 0.8714, no simple ratio
FRAC0=(0.237,0.413)              # general position for the centroid

def rot2(v,deg):
    t=np.radians(deg); c,s=np.cos(t),np.sin(t); return np.array([[c,-s],[s,c]])@v
def _frame(orient=ORIENT):
    C=np.zeros(2); O=CO*np.array([0.,1.])
    N1=CN*rot2(np.array([0.,1.]), A_OCN); N2=CN*rot2(np.array([0.,1.]),-A_OCN)
    X=np.array([C,O,N1,N2]); X=X-X.mean(0)
    return np.array([rot2(x,orient) for x in X])
def build(orient=ORIENT): return _frame(orient)
def build_flip(orient=ORIENT):
    """amide flip: O and N1 exchanged, each site keeping its own bond length"""
    C=np.zeros(2)
    Of=CO*rot2(np.array([0.,1.]), A_OCN)      # O where N1 was, at the C-O distance
    N1f=CN*np.array([0.,1.])                  # N1 where O was, at the C-N distance
    N2=CN*rot2(np.array([0.,1.]),-A_OCN)
    X=np.array([C,Of,N1f,N2]); X=X-X.mean(0)
    return np.array([rot2(x,orient) for x in X])
def dists(X): return np.array([np.linalg.norm(X[i]-X[j]) for i in range(4) for j in range(i+1,4)])

# ---- internal modes -------------------------------------------------------------------
def rigid_span(X):
    cols=[np.tile([1.,0.],4),np.tile([0.,1.],4),np.column_stack([-X[:,1],X[:,0]]).ravel()]
    return np.linalg.qr(np.column_stack(cols))[0]
def affine_span(X):
    cols=[np.tile([1.,0.],4),np.tile([0.,1.],4),np.column_stack([-X[:,1],X[:,0]]).ravel()]
    for a,b in ((0,0),(1,1),(0,1)):
        E=np.zeros((2,2)); E[a,b]=E[b,a]=1.; cols.append((X@E).ravel())
    return np.linalg.qr(np.column_stack(cols))[0]
def uniform_stretch(X): 
    v=X.ravel().copy(); return v/np.linalg.norm(v)
def modes(X):
    """mode 1 symmetric breathing, mode 2 antisymmetric rocking, both purged of rigid motion"""
    C=X[0]; u=[(X[i]-C)/np.linalg.norm(X[i]-C) for i in range(1,4)]   # to O, N1, N2
    v1=np.zeros((4,2)); v1[1]=u[0]; v1[2]=-u[1]; v1[3]=-u[2]          # O out, both N in
    v2=np.zeros((4,2)); v2[2]=u[1]; v2[3]=-u[2]                       # one N out, one in
    Q=rigid_span(X); out=[]
    for v in (v1.ravel(),v2.ravel()):
        w=v-Q@(Q.T@v); out.append(w/np.linalg.norm(w))
    w1,w2=out
    w2=w2-w1*(w1@w2); w2=w2/np.linalg.norm(w2)                        # exact orthogonality
    return w1,w2
def apply_mode(X,w,amp):
    return X+amp*w.reshape(4,2)

# ---- oblique 2D cell -------------------------------------------------------------------
def cell_matrix(cell=CELL):
    a,b,g=cell; g=np.radians(g); return np.array([[a,b*np.cos(g)],[0.,b*np.sin(g)]])
def cell_area(cell=CELL): return float(abs(np.linalg.det(cell_matrix(cell))))
def to_frac(X,cell=CELL,frac0=FRAC0):
    return (np.linalg.solve(cell_matrix(cell),X.T)).T+np.array(frac0)
def recip(cell=CELL): return np.linalg.inv(cell_matrix(cell)).T
def hkl_for(cell,dmin):
    Br=recip(cell)
    hm=int(np.ceil(1/dmin/np.linalg.norm(Br[:,0])))+2; km=int(np.ceil(1/dmin/np.linalg.norm(Br[:,1])))+2
    H=[]
    for h in range(-hm,hm+1):
        for k in range(-km,km+1):
            if (h,k)==(0,0): continue
            if (h>0) or (h==0 and k>0):
                if np.linalg.norm(Br@np.array([h,k]))<=1/dmin: H.append((h,k))
    return np.array(H,float)
def svec(H,cell=CELL): return (recip(cell)@H.T).T
def sf_at(S,Xc,Z,B,frac0=None,cell=CELL):
    """structure factor at arbitrary Cartesian reciprocal vectors; position shift is a phase only"""
    s2=(S**2).sum(1); f=Z[None,:]*np.exp(-B*s2[:,None]/4)
    F=(f*np.exp(2j*np.pi*(S@Xc.T))).sum(1)
    return F,s2
def sf(H,Xc,Z,cell,B,phase=False):
    F,s2=sf_at(svec(H,cell),Xc,Z,B)
    return (np.abs(F)**2,s2,np.angle(F),F) if phase else (np.abs(F)**2,s2)
def solvent_fraction(X,cell=CELL,frac0=FRAC0,n=320):
    A=cell_matrix(cell); u=(np.arange(n)+.5)/n
    G=np.stack(np.meshgrid(u,u,indexing="ij"),-1).reshape(-1,2); P=(A@G.T).T
    fr=to_frac(X,cell,frac0); occ=np.zeros(len(P),bool)
    for f_,r in zip(fr,VDW):
        for sx in (-1,0,1):
            for sy in (-1,0,1):
                occ|=(np.linalg.norm(P-(A@(f_+np.array([sx,sy]))),axis=1)<r)
    return float(1-occ.mean())
def min_image_contact(X,cell=CELL,frac0=FRAC0):
    A=cell_matrix(cell); P=(A@to_frac(X,cell,frac0).T).T; best=np.inf
    for sx in (-2,-1,0,1,2):
        for sy in (-2,-1,0,1,2):
            if sx==0 and sy==0: continue
            Q=P+(A@np.array([sx,sy]))
            best=min(best,float(np.linalg.norm(P[:,None,:]-Q[None,:,:],axis=2).min()))
    return best
def mirror_op(ang_deg):
    """reflection matrix across a line at ang_deg from +x"""
    t=np.radians(2*ang_deg); return np.array([[np.cos(t),np.sin(t)],[np.sin(t),-np.cos(t)]])
