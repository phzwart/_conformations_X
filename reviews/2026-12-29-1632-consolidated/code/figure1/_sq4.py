
import sys; sys.path.insert(0,".")
import numpy as np, pickle
from urea import svec
from ureago import X0, CELL, H, NOISE, derivs
from ureares import Iof, rigid_basis, shares, iso95, NSET, REF_OFF
from scipy.optimize import least_squares
DCUT=2.2
d=1.0/np.linalg.norm(svec(H),axis=1); MASK=d>=DCUT
print("reflections: %d of %d kept at %.1f A or lower resolution"%(MASK.sum(),len(H),DCUT))
print("observations per parameter: %.2f  (9 parameters)"%(MASK.sum()/9.0))
BONDS=[(0,1),(0,2),(0,3)]; ANG=[(1,0,2),(1,0,3),(2,0,3)]
SB, SA = 0.02, 2.0
Rg=rigid_basis(X0); Pr=np.eye(8)-Rg@Rg.T
U=np.linalg.svd(Pr)[0][:,:5]                      # orthonormal basis of the internal subspace
cs=lambda a,b: float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
rms_of=lambda v: float(np.sqrt((v.reshape(4,2)**2).sum(1).mean()))
def bl(X): return np.array([np.linalg.norm(X[i]-X[j]) for i,j in BONDS])
def ang(X):
    o=[]
    for i,c,j in ANG:
        u=X[i]-X[c]; v=X[j]-X[c]
        o.append(np.degrees(np.arccos(np.clip(u@v/(np.linalg.norm(u)*np.linalg.norm(v)),-1,1))))
    return np.array(o)
B_ID,A_ID=bl(X0),ang(X0)
def num_jac(f,eps=1e-6):
    b=f(X0); J=np.zeros((len(b),8))
    for c in range(8):
        dd=np.zeros(8); dd[c]=eps
        J[:,c]=(f((X0.ravel()+dd).reshape(4,2))-f((X0.ravel()-dd).reshape(4,2)))/(2*eps)
    return J
JB_,JA_=num_jac(bl),num_jac(ang)
HR=(JB_/SB).T@(JB_/SB)+(JA_/SA).T@(JA_/SA)
ev,V=np.linalg.eigh(Pr@HR@Pr); keep=np.argsort(ev)[3:]; o=np.argsort(ev[keep])
lam=ev[keep][o]; W=V[:,keep[o]]; SOFT=W[:,0]
print("restraint eigenvalues: %s   soft/stiff %.1f"%(" ".join("%.3g"%x for x in lam),lam[-1]/lam[0]))
JIall,_=derivs(CELL); JI=JIall[MASK]
I0=Iof(X0); s=I0[MASK].mean()/3.0
print('mean I/sigma on the kept reflections: %.2f'%(I0[MASK].mean()/s))
A=(JI/s).T@(JI/s)
A_i,H_i=U.T@A@U, U.T@HR@U; e=U.T@SOFT; e/=np.linalg.norm(e)
alpha=float(e@A_i@e); wl=float(e@H_i@e)
print("\nalong the softest restraint mode: data curvature %.4g, restraint curvature %.4g, ratio %.3f"%(alpha,wl,alpha/wl))
se_data=float(np.sqrt(np.linalg.pinv(A_i)[0,0]*0+e@np.linalg.pinv(A_i)@e))
se_both=float(np.sqrt(e@np.linalg.inv(A_i+H_i)@e))
print("per-dataset standard error along it: %.4f A (data alone), %.4f A (with restraints)"%(se_data,se_both))
print("shrinkage of a real change along it: %.3f"%float(e@np.linalg.inv(A_i+H_i)@A_i@e))
CONV=[]
def refine(Iobs,Xr,restrain=True):
    def res(v):
        X=v.reshape(4,2); r=[(Iobs-Iof(X)[MASK])/s]
        if restrain: r += [(bl(X)-B_ID)/SB,(ang(X)-A_ID)/SA]
        return np.concatenate(r)
    r=least_squares(res,Xr.ravel(),method="lm",max_nfev=20000)
    CONV.append(int(r.status>0)); return r.x.reshape(4,2)
q_c=iso95(NSET,5); q_d=iso95(NSET,int(MASK.sum()))
def seq(v,q):
    n=0
    for i in range(len(q)):
        if i<len(v) and v[i]>q[i]: n+=1
        else: break
    return n
print("\n%-14s | %-32s | %-16s"%("arm","coordinates (ensemble)","maps"))
print("%-14s | %6s %7s %8s %8s | %6s %8s"%("","called","share","cos soft","spread","called","share"))
res={}
for tag,restrain in (("restrained",True),("no restraints",False)):
    out=[]
    for k in range(16):
        rng=np.random.default_rng(900+41*k)
        Xr=X0+rng.normal(0,REF_OFF,(4,2))
        Iobs=np.array([I0[MASK]+rng.normal(0,s,int(MASK.sum())) for _ in range(NSET)])
        M=np.array([refine(Iobs[i],Xr,restrain) for i in range(NSET)])
        C=(M.reshape(NSET,8)-X0.ravel())@Pr.T
        if not np.isfinite(C).all(): continue
        vc,Cc=shares(C); _,_,vt1=np.linalg.svd(Cc,full_matrices=False)
        Yd=(Iobs-Iof(Xr)[MASK])/s; vd,Yc=shares(Yd)
        proj=C@SOFT
        out.append((seq(vc,q_c),vc[0],cs(vt1[0],SOFT),rms_of(C.reshape(NSET,4,2).std(0).ravel()),
                    seq(vd,q_d),vd[0],float(np.std(proj)),float(np.mean(np.abs(proj)/se_both))))
    a=np.array(out); m=np.median(a,axis=0)
    print("%-14s   fits converged: %d of %d"%("",sum(CONV),len(CONV))); CONV.clear()
    res[tag]=dict(m=m,nc=np.bincount(a[:,0].astype(int),minlength=6).tolist(),
                  nd=np.bincount(a[:,4].astype(int),minlength=4).tolist())
    print("%-14s | %6.1f %7.3f %8.3f %8.4f | %6.1f %8.4f"%(tag,m[0],m[1],m[2],m[3],m[4],m[5]))
    print("%-14s   called %s / maps %s"%("",res[tag]["nc"],res[tag]["nd"]))
    print("%-14s   ensemble spread along the soft mode %.4f A; per-dataset |t| along it %.2f"%("",m[6],m[7]))


# --- name the leading restrained direction ---
Ai,Hi=U.T@A@U,U.T@HR@U
print("\ndata curvature along each restraint eigenmode (soft first):")
for i in range(5):
    ei=U.T@W[:,i]; ei/=np.linalg.norm(ei)
    al=float(ei@Ai@ei); la=float(ei@Hi@ei)
    pred=al/(al+la)**2
    print("  mode %d: lambda %7.3g  alpha %9.3g  alpha/wl %7.3f  predicted variance %.3e  sd %.4f A"%(
        i+1,la,al,al/la,pred,np.sqrt(pred)))
Cov=np.linalg.inv(Ai+Hi)@Ai@np.linalg.inv(Ai+Hi)
evc,Vc=np.linalg.eigh(Cov); ordc=np.argsort(evc)[::-1]
print("\npredicted refined-coordinate covariance, leading directions:")
for k in range(3):
    v=Vc[:,ordc[k]]; vv=U@v
    print("  %d: sd %.4f A  share %.3f | cos to restraint modes %s"%(
        k+1,np.sqrt(evc[ordc[k]]),evc[ordc[k]]/evc.sum(),
        " ".join("%.2f"%cs(vv,W[:,i]) for i in range(5))))
    print("     changes bonds %s A, angles %s deg (unit step)"%(
        np.round(JB_@vv,3).tolist(),np.round(JA_@vv,1).tolist()))
lead=U@Vc[:,ordc[0]]
print("\nobserved leading component vs this prediction:")
for tag in ("restrained",):
    pass
rng=np.random.default_rng(900)
Xr=X0+rng.normal(0,REF_OFF,(4,2))
Iobs=np.array([I0[MASK]+rng.normal(0,s,int(MASK.sum())) for _ in range(NSET)])
M=np.array([refine(Iobs[i],Xr,True) for i in range(NSET)])
C=(M.reshape(NSET,8)-X0.ravel())@Pr.T
vc,Cc=shares(C); _,_,vt1=np.linalg.svd(Cc,full_matrices=False)
print("  cos(observed leading, predicted leading) = %.3f"%cs(vt1[0],lead))
print("  cos(observed leading, each restraint mode) = %s"%" ".join("%.2f"%cs(vt1[0],W[:,i]) for i in range(5)))
print("  observed leading changes bonds %s A, angles %s deg (unit step)"%(
    np.round(JB_@vt1[0],3).tolist(),np.round(JA_@vt1[0],1).tolist()))
print("  observed shares %s"%np.round(vc[:3],3).tolist())

print("\ndone")
