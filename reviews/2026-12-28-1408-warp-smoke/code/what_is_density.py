
import sys; sys.path.insert(0,".")
from mw import *
M=prep(); F=pickle.load(open(DM/"k33_d0_all.pkl","rb"))["F"]; z=F.z/F.gsc; T=F.T/F.gsc[:,None]; sh=M["shell"]; s=M["s_cart"]; d=M["dref"]; r=np.linalg.norm(s,axis=1); ct=s[:,2]/r; ph=np.arctan2(s[:,1],s[:,0]); cen=M["cen"]; n=len(z)
from scipy.special import lpmv
def fit(X,y,seed=0):
    # variance explained on reflections left out, five parts
    p=np.random.default_rng(seed).integers(0,5,n); o=np.zeros(n)
    for k in range(5): a=p!=k; G=X[a].T@X[a]; o[~a]=X[~a]@np.linalg.solve(G+1e-8*np.trace(G)/len(G)*np.eye(len(G)),X[a].T@y[a])
    return 1-((y-o)**2).sum()/(y**2).sum()
S=[(sh==k)*1. for k in range(NS)]; ang=[lpmv(m,l,ct)*f(m*ph) for l in (2,4,6,8) for m in range(0,l+1,4) for f in ((np.cos,np.sin) if m else (np.cos,))]; q=(r/r.max())**2
W=np.sqrt(M["obs"].mean(1))
sets={"scale per shell x E":[z*a for a in S],"direction x E (absorption, anisotropy)":[z*a*b for a in ang for b in (1,q)],"E^3 and E^5 (detector, extinction)":[z**3,z**5,z**3*q],"index l, slabs x E":[z*np.cos(2*np.pi*M["hkl"][:,2]/k) for k in (2,3,4,8)]+[z*np.sin(2*np.pi*M["hkl"][:,2]/k) for k in (3,4,8)],"centric or not":[z*cen,cen*1.,1.-cen],"constant per shell":S}
for k in range(3): print("component",k+1,{a:round(float(fit(np.array(b).T,T[:,k])),3) for a,b in sets.items()},"all together %.3f"%fit(np.concatenate([np.array(b) for b in sets.values()]).T,T[:,k]))
rg=np.random.default_rng(0); print("reference, random component",round(float(fit(np.concatenate([np.array(b) for b in sets.values()]).T,rg.normal(size=n))),3))
e2=np.minimum((z**2),9); b=np.digitize(z,np.quantile(z,[.1,.25,.5,.75,.9])); print("rms of the components by size of E, weakest to strongest",[[round(float(1e3*np.sqrt((T[b==k,j]**2).mean())),1) for k in range(6)] for j in range(3)],"mean E",[round(float(z[b==k].mean()),2) for k in range(6)])
# where would real changes of the atoms put their power? random per-atom changes, same maps
H=M["hkl"].astype(np.int32); amp=np.sqrt(M["eps"]*M["Sig"]); dbl=np.where(cen,1.,2.); gr=lambda v:np.array(gemmi.ComplexAsuData(CELL,SG,H,(v*dbl*amp*M["phase"]).astype(np.complex64)).transform_f_phi_to_map(sample_rate=3.0),copy=True); SH=gr(np.ones(n)).shape; P,I,O=copies(X0_); G=np.stack(np.meshgrid(*[np.arange(a)/a for a in SH],indexing="ij"),-1).reshape(-1,3)@ORT.T; dp=cKDTree(P).query(G)[0]; Pw=copies(XW)[0]; dw=cKDTree(Pw).query(G)[0]; reg={"protein":dp<1.6,"waters":(dw<1.4)&(dp>=1.6),"rest near":(dp>=1.6)&(dp<3.5)&(dw>=1.4),"bulk":(dp>=3.5)&(dw>=1.4)}
def pw(v): m=gr(v).ravel()**2; m/=m.mean(); return {a:round(float(m[k].mean()),2) for a,k in reg.items()}
print("volume",{a:round(float(k.mean()),2) for a,k in reg.items()})
for k in range(3): print("power per volume, component",k+1,pw(T[:,k]))
q4=1/d**2/4; u=np.conj(M["phase"])/amp; hf=H.astype(float)
def atoms(kind,X,B,occ):
    out=np.zeros(n)
    c=rg.normal(size=(len(X),3)); c0=rg.normal(size=len(X)); fr=X@FRC.T
    for s_ in GO:
        h_=hf@(np.array(s_.rot)/24); e=np.exp(2j*np.pi*(h_@fr.T))*np.exp(2j*np.pi*(hf@(np.array(s_.tran)/24)))[:,None]*np.exp(-np.outer(q4,B))*occ*np.exp(-6*q4)[:,None]
        out=out+((e*(2j*np.pi*((h_@FRC)@c.T)) if kind=="shift" else e*c0*(q4[:,None] if kind=="B" else 1)).sum(1)*u).real
    return out
bp=np.array([a[5] for a in AT]); bw=np.array([a[5] for a in WAT]); ow=np.array([a[6] for a in WAT])
print("made-up changes for comparison: every protein atom shifts by itself",pw(atoms("shift",X0_,bp,1.)),"| every B by itself",pw(atoms("B",X0_,bp,1.)),"| waters, occupancy",pw(atoms("occ",XW,bw,ow)),"| noise",pw(rg.normal(size=n)*np.sqrt((T[:,0]**2).mean())))
