"""Penultimate rotamer library (Lovell, Word, Richardson & Richardson 2000) as PHENIX ships it.
Chi axes and the named rotamers' modal angles and frequencies are read from the library's own file.
The atoms each chi turns are derived from the residue's bonding, not from a table: cut the axis bond
and take the component on the far side."""
import os,mmtbx.rotamer,numpy as np
PROPS=os.path.join(os.path.dirname(mmtbx.rotamer.__file__),"sidechain_angles.props")

def load():
    P={}
    for line in open(PROPS):
        line=line.strip()
        if line and "=" in line:
            k,v=line.split("=",1); P[k.strip()]=v.strip().strip('"')
    L={}
    for a in [x.strip() for x in P["aminoacids"].split(",")]:
        n=int(P.get(a+".chis","0") or 0)
        if not n: continue
        axes=[tuple(x.strip() for x in P[a+".chi%d"%(i+1)].split(",")) for i in range(n) if a+".chi%d"%(i+1) in P]
        names=[r for r in P.get(a+".rotamers","").split(",") if r]
        fr=[float(f.strip().rstrip("%")) for f in P.get(a+".frequencies","").split(",") if f.strip()]
        rot={}
        for r in names:
            s=P.get(a+"."+r)
            if s is None: continue
            try: rot[r]=[float(x) for x in s.split()]
            except ValueError: pass
        if axes and rot:
            L[a.upper()]=dict(nchi=n,axes=axes,rot=rot,
                              freq=dict(zip(names,fr)) if len(fr)==len(names) else {})
    return L
LIB=load()

def dihe(a,b,c,d):
    b0,b1,b2=a-b,c-b,d-c; b1=b1/np.linalg.norm(b1)
    v=b0-np.dot(b0,b1)*b1; w=b2-np.dot(b2,b1)*b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1,v),w),np.dot(v,w))))

def chis(resname,d):
    L=LIB.get(resname)
    if not L: return []
    return [dihe(*[d[n][1] for n in ax]) for ax in L["axes"] if all(n in d for n in ax)]

def bonds(d,cut=1.95):
    """adjacency of a residue's heavy atoms, by distance"""
    nm=list(d); X=np.array([d[k][1] for k in nm]); A={k:set() for k in nm}
    D=np.linalg.norm(X[:,None]-X[None],axis=2)
    for i in range(len(nm)):
        for j in range(i+1,len(nm)):
            if D[i,j]<cut: A[nm[i]].add(nm[j]); A[nm[j]].add(nm[i])
    return A

def distal(d,axis):
    """atoms that move when this chi turns: the side of the b-c bond that c is on"""
    a,b,c,_=axis
    if b not in d or c not in d: return []
    A=bonds(d); A[b].discard(c); A[c].discard(b)
    seen={c}; st=[c]
    while st:
        u=st.pop()
        for v in A[u]:
            if v not in seen: seen.add(v); st.append(v)
    return sorted(seen-{"N","CA","C","O","OXT"})

SYM={"PHE":180.,"TYR":180.,"ASP":180.,"GLU":180.}   # terminal chi defined modulo 180

def dchi(resname,v,cur):
    """largest chi difference, with the terminal symmetry of the ring and carboxylate types"""
    n=min(len(v),len(cur)); o=0.
    for i in range(n):
        m=SYM.get(resname,360.) if i==n-1 and resname in SYM else 360.
        e=abs((v[i]-cur[i]+m/2)%m-m/2); o=max(o,e)
    return o

def candidates(resname,d,keep=97.0,maxn=12,tol=35.):
    """named rotamers other than the modelled one, most populated first, to a frequency share"""
    L=LIB.get(resname)
    if not L: return []
    cur=chis(resname,d)
    out=[]
    for r,v in sorted(L["rot"].items(),key=lambda t:-L["freq"].get(t[0],0)):
        if cur and len(cur)>=len(v) and dchi(resname,v,cur[:len(v)])<tol: continue   # already modelled
        out.append((r,v,L["freq"].get(r,float("nan"))))
    tot=0; sel=[]
    for r,v,f in out:
        sel.append((r,v,f)); tot+=0 if f!=f else f
        if tot>=keep or len(sel)>=maxn: break
    return sel
