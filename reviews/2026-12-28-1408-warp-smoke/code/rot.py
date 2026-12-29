"""Alternate side-chain conformations generated from each crystal's difference map.
From the single starting model, with scale, B, rigid motion, stretch and the warp fields taken out.
For each residue a chi-angle grid; each trial is a signed pair, new rotamer minus the modelled one,
carrying one occupancy.  Scored against the same fit in all 34 apo crystals."""
import sys; sys.path.insert(0,".")
import low1; from low1 import *
from scipy.spatial.transform import Rotation as Rot

# side chains that can turn, and the atoms that move for each chi
CHI={"ARG":[("CA","CB",["CG","CD","NE","CZ","NH1","NH2"]),("CB","CG",["CD","NE","CZ","NH1","NH2"])],
     "LYS":[("CA","CB",["CG","CD","CE","NZ"]),("CB","CG",["CD","CE","NZ"])],
     "GLU":[("CA","CB",["CG","CD","OE1","OE2"]),("CB","CG",["CD","OE1","OE2"])],
     "GLN":[("CA","CB",["CG","CD","OE1","NE2"]),("CB","CG",["CD","OE1","NE2"])],
     "MET":[("CA","CB",["CG","SD","CE"]),("CB","CG",["SD","CE"])],
     "ASP":[("CA","CB",["CG","OD1","OD2"])],"ASN":[("CA","CB",["CG","OD1","ND2"])],
     "HIS":[("CA","CB",["CG","ND1","CD2","CE1","NE2"])],
     "PHE":[("CA","CB",["CG","CD1","CD2","CE1","CE2","CZ"])],
     "TYR":[("CA","CB",["CG","CD1","CD2","CE1","CE2","CZ","OH"])],
     "TRP":[("CA","CB",["CG","CD1","CD2","NE1","CE2","CE3","CZ2","CZ3","CH2"])],
     "LEU":[("CA","CB",["CG","CD1","CD2"])],"ILE":[("CA","CB",["CG1","CG2","CD1"])],
     "SER":[("CA","CB",["OG"])],"THR":[("CA","CB",["OG1","CG2"])],
     "CYS":[("CA","CB",["SG"])],"VAL":[("CA","CB",["CG1","CG2"])]}

def model():
    """the starting model, grouped by residue: atom names, elements, coordinates, B"""
    st=gemmi.read_structure(str(mac.REFP)); st.remove_alternative_conformations(); st.remove_hydrogens()
    R={}
    for ch in st[0]:
        for r in ch:
            if r.name not in CHI: continue
            d={a.name:(a.element.name,np.array(a.pos.tolist()),a.b_iso) for a in r}
            if not all(n in d for c in CHI[r.name] for n in (c[0],c[1])): continue
            R[(ch.name,r.seqid.num)]=(r.name,d)
    return R

def turn(d,axa,axb,moving,ang):
    """rotate the moving atoms about the axis, in degrees"""
    a,b=d[axa][1],d[axb][1]; u=(b-a)/np.linalg.norm(b-a); M=Rot.from_rotvec(np.deg2rad(ang)*u).as_matrix()
    return [(d[n][0],(d[n][1]-b)@M.T+b,d[n][2]) for n in moving if n in d]

def pair(d,moving,new):
    """one column: the new rotamer minus the modelled one, mass conserved"""
    old=[(d[n][0],d[n][1],d[n][2]) for n in moving if n in d]
    el=[e for e,_,_ in new]; xs=np.array([x for _,x,_ in new]); bs=np.array([b for _,_,b in new])
    eo=[e for e,_,_ in old]; xo=np.array([x for _,x,_ in old]); bo=np.array([b for _,_,b in old])
    return column(el,xs,bs)-column(eo,xo,bo)

def scan(angles=range(30,360,30),chi2=False,only=None,out="rot.pkl"):
    B=base(); RES=model(); keys=[k for k in RES if only is None or k in only]
    # residual of every apo crystal, everything removed
    print("residuals of the 34 apo crystals",flush=True)
    Rs={}
    for n in range(34):
        fits,R=residuals(B,n,B["P"][n],dict(np.load(DA/("K%02d.npz"%n)))); Rs[n]=R["density"]
        if n%8==0: print("   crystal",n,flush=True)
    W=np.ones(len(sh))  # unit weights: residuals already on the gsc scale
    o={}
    for ki,k in enumerate(keys):
        nm,d=RES[k]; chis=CHI[nm][:2 if chi2 else 1]
        for ci,(axa,axb,moving) in enumerate(chis):
            for ang in angles:
                new=turn(d,axa,axb,moving,ang)
                if len(new)<len(moving): continue
                if min(np.linalg.norm(x-d[n2][1]) for _,x,_ in new for n2 in d) > 1e9: continue
                c=pair(d,moving,new); den=float(c@(c*W))
                if den<1e-9: continue
                f=np.array([float(c@(Rs[n]*W))/den for n in range(34)])
                o[(k[0],k[1],nm,ci+1,ang)]=f
        if ki%20==0: print("  residue %d/%d %s%d %s"%(ki,len(keys),k[0],k[1],nm),flush=True)
    pickle.dump(o,open(LO/out,"wb"),protocol=4); print("saved",len(o),"trials")
    return o
