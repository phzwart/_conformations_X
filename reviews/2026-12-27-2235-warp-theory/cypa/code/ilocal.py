"""Second layer: every residue in its own frame. Works on what each crystal shows beyond the shared mean (intensity-likelihood score / curvature, frame, B and scale already out).
Per residue and crystal: backbone and side chain each move as rigid pieces (3 shifts + 3 turns), change B and change overall amount. Those are removed; a change of SHAPE is what is left."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from iframe import *
import numpy as np
def local_design(M):
    f=OUT/"local.pkl"
    if f.exists(): return pickle.load(open(f,"rb"))
    H=M["hkl"].astype(int); cell=gemmi.UnitCell(*dat["3K0N"]["cell"]); O=np.array(cell.frac.mat.tolist()); s2=1/M["dref"]**2; q=s2/4; u=np.conj(M["phase"])/np.sqrt(M["eps"]*M["Sig"]); FF={e:sum(a*np.exp(-b*q) for a,b in zip(gemmi.Element(e).it92.a,gemmi.Element(e).it92.b))+gemmi.Element(e).it92.c for e in {a[3] for a in A0}}; ops=[(np.array(o.rot)/24,np.array(o.tran)/24) for o in GO]; byr={}; [byr.setdefault(a[0],[]).append(a) for a in A0]; C=[];tg=[]
    for r,ats in byr.items():
        g={}
        for a in ats:
            x=O@a[4]; e=FF[a[3]]*np.exp(-a[5]*q); f0=0; d=0
            for R,t in ops: hR=H@R; z=e*np.exp(2j*np.pi*(hR@x+H@t)); f0=f0+z; d=d+2j*np.pi*(hR@O).T*z
            g[a[2]]=((f0*u).real,(d*u).real,(-q*f0*u).real,a[4])
        for part,sel in(("bb",[k for k in g if k in("N","CA","C","O")]),("sc",[k for k in g if k not in("N","CA","C","O")])):
            if not sel: continue
            c0=np.mean([g[k][3] for k in sel],0)
            for i in range(3): C.append(sum(g[k][1][i] for k in sel)); tg.append((r,part,"t%d"%i))
            if len(sel)>=3:
                for i in range(3): C.append(sum((np.cross(np.eye(3)[i],g[k][3]-c0)[:,None]*g[k][1]).sum(0) for k in sel)); tg.append((r,part,"r%d"%i))
            C.append(sum(g[k][2] for k in sel)*5); tg.append((r,part,"B")); C.append(sum(g[k][0] for k in sel)); tg.append((r,part,"q"))
    X=np.array(C,np.float64).T; pickle.dump((X,tg),open(f,"wb")); return X,tg
def ring_design(M):
    """shape descriptors per residue in its local frame: carbon-like density at 12 chi1 positions and at two shells of 6 points around the side-chain end"""
    f=OUT/"shape.pkl"
    if f.exists(): return pickle.load(open(f,"rb"))
    from omit_scan import ring
    H=M["hkl"].astype(int); cell=gemmi.UnitCell(*dat["3K0N"]["cell"]); O=np.array(cell.frac.mat.tolist()); s2=1/M["dref"]**2; q=s2/4; u=np.conj(M["phase"])/np.sqrt(M["eps"]*M["Sig"]); fC=sum(a*np.exp(-b*q) for a,b in zip(gemmi.Element("C").it92.a,gemmi.Element("C").it92.b))+gemmi.Element("C").it92.c; ops=[(np.array(o.rot)/24,np.array(o.tran)/24) for o in GO]; byr={}; [byr.setdefault(a[0],[]).append(a) for a in A0]; C=[];tg=[]
    for r,ats in byr.items():
        P={a[2]:a[4] for a in ats}; Bm=np.mean([a[5] for a in ats]); 
        if not all(k in P for k in("N","CA","CB")): continue
        pts=[*ring(P["N"],P["CA"],P["CB"])[::3]]; end=ats[-1][4] if ats[-1][2] not in("O",) else P["CB"]; far=max((a[4] for a in ats if a[2] not in("N","CA","C","O")),key=lambda x:np.linalg.norm(x-P["CA"])); e1=(far-P["CA"])/np.linalg.norm(far-P["CA"]); v=np.cross(e1,P["N"]-P["CA"]); v/=np.linalg.norm(v); w=np.cross(e1,v); pts+=[far+1.5*s*d for d in(e1,v,w) for s in(1,-1)]
        for i,x in enumerate(pts): fx=O@x; e=fC*np.exp(-Bm*q); C.append((e*sum(np.exp(2j*np.pi*((H@R)@fx+H@t)) for R,t in ops)*u).real); tg.append((r,i))
    X=np.array(C).T; pickle.dump((X,tg),open(f,"wb")); return X,tg

def frame_design(M):
    """one rigid frame per residue (3 shifts, 3 turns about CA, side chain carried along) + backbone B + side-chain B"""
    f=OUT/"frame.pkl"
    if f.exists(): return pickle.load(open(f,"rb"))
    H=M["hkl"].astype(int); cell=gemmi.UnitCell(*dat["3K0N"]["cell"]); O=np.array(cell.frac.mat.tolist()); q=1/M["dref"]**2/4; u=np.conj(M["phase"])/np.sqrt(M["eps"]*M["Sig"]); FF={e:sum(a*np.exp(-b*q) for a,b in zip(gemmi.Element(e).it92.a,gemmi.Element(e).it92.b))+gemmi.Element(e).it92.c for e in {a[3] for a in A0}}; ops=[(np.array(o.rot)/24,np.array(o.tran)/24) for o in GO]; byr={}; [byr.setdefault(a[0],[]).append(a) for a in A0]; C=[];tg=[]
    for r,ats in byr.items():
        ca=[a[4] for a in ats if a[2]=="CA"][0]; T=0;Ro=0;Bb=0;Bs=0
        for a in ats:
            x=O@a[4]; e=FF[a[3]]*np.exp(-a[5]*q); f0=0; d=0
            for R,t in ops: hR=H@R; z=e*np.exp(2j*np.pi*(hR@x+H@t)); f0=f0+z; d=d+2j*np.pi*(hR@O).T*z
            d=(d*u).real; T=T+d; Ro=Ro+np.array([(np.cross(np.eye(3)[i],a[4]-ca)[:,None]*d).sum(0) for i in range(3)]); b=(-q*f0*u).real*5
            if a[2] in("N","CA","C","O"): Bb=Bb+b
            else: Bs=Bs+b
        for i in range(3): C+=[T[i],Ro[i]]; tg+=[(r,"t%d"%i),(r,"r%d"%i)]
        C.append(Bb); tg.append((r,"Bb"))
        if not np.isscalar(Bs): C.append(Bs); tg.append((r,"Bs"))
    X=np.array(C,np.float64).T; pickle.dump((X,tg),open(f,"wb")); return X,tg
