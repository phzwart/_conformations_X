
import sys; sys.path.insert(0,".")
import numpy as np
from ureago import X0, CELL, H, B0, NOISE, derivs
from ureares import Iof, rigid_basis, shares, iso95, NSET, REF_OFF, synth
from scipy.optimize import least_squares
BONDS=[(0,1),(0,2),(0,3)]; ANG=[(1,0,2),(1,0,3),(2,0,3)]   # O-C-N1, O-C-N2, N1-C-N2
Rg=rigid_basis(X0); Pr=np.eye(8)-Rg@Rg.T
cs=lambda a,b: float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
rms_of=lambda v: float(np.sqrt((v.reshape(4,2)**2).sum(1).mean()))
def bl(X): return np.array([np.linalg.norm(X[i]-X[j]) for i,j in BONDS])
def ang(X):
    out=[]
    for i,c,j in ANG:
        u=X[i]-X[c]; v=X[j]-X[c]
        out.append(np.degrees(np.arccos(np.clip(u@v/(np.linalg.norm(u)*np.linalg.norm(v)),-1,1))))
    return np.array(out)
B_ID, A_ID = bl(X0), ang(X0)
print("bonds %s A ; angles %s deg"%(np.round(B_ID,3).tolist(),np.round(A_ID,1).tolist()))
# antisymmetric C-N stretch, built from the bond directions
AS=np.zeros((4,2))
for k,n in enumerate((2,3)):
    u=X0[n]-X0[0]; u=u/np.linalg.norm(u); AS[n]=u*(1 if k==0 else -1)
AS=Pr@AS.ravel(); AS/=np.linalg.norm(AS)
def num_jac(f,eps=1e-6):
    base=f(X0); J=np.zeros((len(base),8))
    for c in range(8):
        d=np.zeros(8); d[c]=eps
        J[:,c]=(f((X0.ravel()+d).reshape(4,2))-f((X0.ravel()-d).reshape(4,2)))/(2*eps)
    return J
JB_, JA_ = num_jac(bl), num_jac(ang)
print("antisym stretch changes bonds %s A, angles %s deg (unit step)"%(
    np.round(JB_@AS,3).tolist(),np.round(JA_@AS,2).tolist()))
def spectrum(sb,sa):
    J=np.vstack([JB_/sb, JA_/sa]) if sa is not None else JB_/sb
    ev,V=np.linalg.eigh(Pr@(J.T@J)@Pr); keep=np.argsort(ev)[3:]; o=np.argsort(ev[keep])
    return ev[keep][o], V[:,keep[o]]
for sa in (3.0,2.0,1.5,1.0):
    lam,W=spectrum(0.02,sa)
    k=int(np.argmax([cs(W[:,i],AS) for i in range(5)]))
    print("angles %.1f deg: eigenvalues %s ; antisym stretch is mode %d at cos %.3f"%(
        sa," ".join("%.3g"%x for x in lam),k+1,cs(W[:,k],AS)))
SA=2.0
q_c=iso95(NSET,5); q_d=iso95(NSET,len(H))
def seq(v,q):
    n=0
    for i in range(len(q)):
        if i<len(v) and v[i]>q[i]: n+=1
        else: break
    return n
def refine(Iobs,s,Xr,sa):
    def res(v):
        X=v.reshape(4,2); r=[(Iobs-Iof(X))/s,(bl(X)-B_ID)/0.02]
        if sa is not None: r.append((ang(X)-A_ID)/sa)
        return np.concatenate(r)
    return least_squares(res,Xr.ravel(),method="lm",max_nfev=8000).x.reshape(4,2)
def one(amp,seed,sa,arrays=False):
    rng=np.random.default_rng(seed)
    Xr=X0+rng.normal(0,REF_OFF,(4,2)); I0=Iof(X0); s=NOISE*I0.mean()
    a=rng.normal(0,amp/rms_of(AS),NSET) if amp>0 else np.zeros(NSET)
    Iobs=np.array([Iof(X0+(a[i]*AS).reshape(4,2))+rng.normal(0,s,len(H)) for i in range(NSET)])
    M=np.array([refine(Iobs[i],s,Xr,sa) for i in range(NSET)])
    C=(M.reshape(NSET,8)-X0.ravel())@Pr.T
    vc,Cc=shares(C); _,_,vt1=np.linalg.svd(Cc,full_matrices=False)
    Yd=(Iobs-Iof(Xr))/s; vd,Yc=shares(Yd); _,_,vt2=np.linalg.svd(Yc,full_matrices=False)
    J,_=derivs(CELL); gd=(J/s).T@vt2[0]
    out=dict(nc=seq(vc,q_c),vc1=vc[0],cos_c=cs(vt1[0],AS),nd=seq(vd,q_d),vd1=vd[0],cos_d=cs(gd,AS),
             spread=rms_of(C.reshape(NSET,4,2).std(0).ravel()),
             shrink=float(np.std(C@AS)/ (amp/rms_of(AS)) ) if amp>0 else np.nan)
    if arrays:
        g,mp=synth(vt2[0],Xr); out["C"]=C; out["map"]=mp; out["grid"]=g
    return out
print("\n%-24s | %-30s | %-20s"%("arm","coordinates","difference maps"))
print("%-24s | %6s %7s %7s %8s | %6s %8s %7s"%("","called","share","cos","spread","called","share","cos"))
z={}
for tag,amp,sa in (("nothing, angles 2.0",0.0,2.0),("antisym 0.008, angles 2.0",0.008,2.0),
                   ("nothing, angles 1.5",0.0,1.5),("antisym 0.008, angles 1.5",0.008,1.5),
                   ("nothing, no restraints",0.0,None),("antisym 0.008, no restraints",0.008,None)):
    R=[one(amp,500+41*k,sa,arrays=(k==0)) for k in range(20)]
    med=lambda kk: float(np.median([r[kk] for r in R]))
    cnt=lambda kk: np.bincount([r[kk] for r in R],minlength=4).tolist()
    print("%-24s | %6.1f %7.3f %7.3f %8.4f | %6.1f %8.4f %7.3f"%(
        tag,med("nc"),med("vc1"),med("cos_c"),med("spread"),med("nd"),med("vd1"),med("cos_d")))
    print("%-24s   called %s / maps %s%s"%("",cnt("nc"),cnt("nd"),
        "" if amp==0 else "  shrinkage of the planted mode %.2f"%med("shrink")))
    if "angles 2.0" in tag:
        key="planted" if amp>0 else "empty"
        z[key+"_C"]=R[0]["C"]; z[key+"_map"]=R[0]["map"]; z["grid"]=R[0]["grid"]
z["AS"]=AS; np.savez("fig1_as2.npz",**z); print("\nsaved fig1_as2.npz")
