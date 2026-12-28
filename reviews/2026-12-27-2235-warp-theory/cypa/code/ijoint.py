"""Joint fit: E ~ CN(D (z + a.t + own frame + R c), beta) with R = scale-B-motion columns, uniform strain and Q shared warp modes; K density components kept orthogonal to all of R.
Warp modes and density components are re-estimated in turn from the training crystals only; the left-out crystal is fitted on half its reflections and scored on the other half."""
import os; os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from iframe import *
import inspect,textwrap
s=inspect.getsource(fitc).replace("def fitc(M,Z,cols,K,R,U,outer=3):","def fitj(M,Z,cols,K,R,U,outer=3,init=None):")
s=s.replace("    for _ in range(4):\n        for _ in range(2)","    if init is not None: z,D,be,g=init['z'].copy(),init['D'].copy(),init['be'].copy(),init['g'].copy(); c[:,:init['c'].shape[1]]=init['c']\n    for _ in range(4 if init is None else 1):\n        for _ in range(2)")
s=s.replace("F.gsc=(g[sh]*sg); return F","F.gsc=(g[sh]*sg); F.g=g; return F"); assert "init['z']" in s and "F.g=g" in s; exec(s)
BYR=list(dict.fromkeys(a[0] for a in A0)); NR=len(BYR); CA=np.array([[a[4] for a in A0 if a[0]==r and a[2]=="CA"][0] for r in BYR]); XC=CA-CA.mean(0)
def shifts(M):
    f=OUT/"shift_c.npy"
    if f.exists(): return np.load(f,mmap_mode="r")
    H=M["hkl"].astype(float); cell=gemmi.UnitCell(*dat["3K0N"]["cell"]); O=np.array(cell.frac.mat.tolist()); q=1/M["dref"]**2/4; u=np.conj(M["phase"])/np.sqrt(M["eps"]*M["Sig"]); FF={e:sum(a*np.exp(-b*q) for a,b in zip(gemmi.Element(e).it92.a,gemmi.Element(e).it92.b))+gemmi.Element(e).it92.c for e in {a[3] for a in A0}}; ops=[(np.array(o.rot)/24,np.array(o.tran)/24) for o in GO]; X=np.zeros((len(q),3,NR),np.complex64)
    for a in A0:
        x=O@a[4]; e=FF[a[3]]*np.exp(-a[5]*q); d=0
        for R,t in ops: hR=H@R; d=d+2j*np.pi*(hR@O).T*(e*np.exp(2j*np.pi*(hR@x+H@t)))
        X[:,:,BYR.index(a[0])]+=(d*u).T
    X=X.reshape(len(q),-1); np.save(f,X); return X       # per Angstrom; order x of all residues, y, z
P9=np.array([np.kron(np.eye(3)[i],XC[:,j]/15) for i in range(3) for j in range(3)]); PT=np.kron(np.eye(3),np.ones(NR)); QB=np.linalg.qr(np.r_[P9,PT].T)[0]; pr=lambda W:W-(W@QB)@QB.T
STR=np.array([(P9[3*i+j]+P9[3*j+i])/(2 if i==j else 1) for i,j in((0,0),(1,1),(2,2),(0,1),(0,2),(1,2))])
D2=((CA[:,None]-CA[None])**2).sum(-1); KG=np.exp(-D2/2/49); CW=np.kron(np.eye(3),.008**2*KG)
def fields(M,R,U,Z,F,cols,FS,nR):   # residual smooth field of every crystal beyond the current fit; frame, strain, scale and B eliminated; components kept in the mean
    sh=M["shell"]; W=[]
    Fr=np.array(FS.real,float)
    for k,m in enumerate(cols):
        off=(U[:,m]+R@F.c[k])*F.gsc; x=F.z+(F.T@F.A[k] if F.T.shape[1] else 0); ce=L.Cells(np.arange(len(sh)),np.zeros(len(sh),int),Z[:,m],np.maximum(M["sZ"][:,m],1e-6),M["cen"],sh,np.array([0]),np.arange(len(sh)),np.array([0]),1,1); _,gr,h=L.cell_loglik(x,(F.D[sh,k],F.beta[sh,k],off.real,off.imag),ce,derivs=2); w=np.maximum(-h,1e-3); y=np.clip(gr/w,-3,3); w=1/(1/w+F.cov[:,0,0])
        Nu=np.zeros((len(sh),10)); Nu[np.arange(len(sh)),sh]=F.z; Nu=np.c_[Nu,R.real[:,:nR]*F.gsc[:,None]]; sw=np.sqrt(w)[:,None]; A=np.c_[Nu,Fr*F.gsc[:,None]]*sw; G=A.T@A; g=A.T@(y*sw[:,0]); n0=Nu.shape[1]; Q=np.linalg.solve(G[:n0,:n0]+1e-6*np.eye(n0)*np.trace(G[:n0,:n0])/n0,np.c_[G[:n0,n0:],g[:n0]]); Gs=G[n0:,n0:]-G[n0:,:n0]@Q[:,:-1]; gs=g[n0:]-G[n0:,:n0]@Q[:,-1]; v=(((y*sw[:,0])**2).sum()-g[:n0]@Q[:,-1])/len(y); W.append(CW@np.linalg.solve(Gs@CW/v+np.eye(len(gs)),gs/v))
    return pr(np.array(W))
def modes(W,Q): V=np.linalg.svd(W-W.mean(0),full_matrices=False)[2][:Q]; return V*np.sqrt(NR)      # each mode has 1 A rms displacement
def path(lab,tr,tag): d=OUT/"joint"; d.mkdir(exist_ok=True); return d/("%s_%s_%s.pkl"%(lab,"".join(map(str,tr)),tag))
def Zof(M,lab): return M["Zo"] if lab=="fr" else pickle.load(open(OUT/(lab+"_Z.pkl"),"rb"))["Z"]
def fitone(M,R0,U,Z,FS,tr,Q,K,rand,lab):
    R1=np.c_[R0,np.asarray(FS)@STR.T]; n1=R1.shape[1]; b=path(lab,tr,"base")
    if not b.exists():
        F=fitj(M,Z,tr,0,R1,U); W=fields(M,R1,U,Z,F,tr,FS,n1); pickle.dump(dict(F=F.__dict__,W=W),open(b,"wb"))
    o=pickle.load(open(b,"rb")); F=L.SeriesFit(**{k:o["F"][k] for k in("z","T","A","D","beta","lam","z0","vz","cov") if k in o["F"]}) if 0 else type("S",(),o["F"])(); W=o["W"]; init=dict(z=F.z,D=F.D,be=F.beta,g=F.g,c=F.c)
    if Q==0 and K==0: Phi=np.zeros((0,3*NR)); return FitBox(o["F"]),R1,Phi,W
    if rand: rg=np.random.default_rng(100*rand+sum(tr)); Lk=np.linalg.cholesky(KG+1e-6*np.eye(NR)); V=pr(np.array([(Lk@rg.normal(size=(NR,3))).T.ravel() for _ in range(Q)])); Phi=np.linalg.qr(V.T)[0].T*np.sqrt(NR)
    else: Phi=modes(W,Q) if Q else np.zeros((0,3*NR))
    for r in range(2 if (K and Q and not rand) else 1):
        R2=np.c_[R1,np.asarray(FS)@Phi.T] if Q else R1; F=fitj(M,Z,tr,K,R2,U,init=init)
        if K and Q and r==0: Wt=fields(M,R2,U,Z,F,tr,FS,n1)+F.c[:,n1:]@Phi; Phi=modes(Wt,Q)
    return F,R2,Phi,None
class FitBox:
    def __init__(s,d): s.__dict__.update(d)
    def theta(s): return np.c_[s.z,s.T]
def jobj(a):
    lab,tr,te,Q,K,rand=a; tag="Q%s%d_K%d"%("r%d_"%rand if rand else "",Q,K); f=path(lab,tr,tag)
    if f.exists(): return
    try:
        t0=time.time(); M=prep(); R,U=nuis(M); FS=shifts(M); Z=Zof(M,lab); F,R2,Phi,W=fitone(M,R,U,Z,FS,tr,Q,K,rand,lab); half=np.random.default_rng(8).random(len(F.z))<.5; o=dict(Phi=Phi,F={k:v for k,v in F.__dict__.items()},lo={})
        for n in te: o["lo"][n]=[score(F,Z[:,n],M["sZ"][:,n],M["obs"][:,n],M,R2,U[:,n],x,y,K) for x,y in((half,~half),(~half,half))]
        pickle.dump(o,open(f,"wb")); print(lab,tr,tag,"%.0fs"%(time.time()-t0),{n:round(np.mean([q[0] for q in v]),4) for n,v in o["lo"].items()},"warp coef (A rms)",{n:np.round(np.mean([q[2][-Q:] for q in v],0),4).tolist() if Q else [] for n,v in o["lo"].items()},flush=True)
    except Exception: import traceback; print("FAILED",a,traceback.format_exc()[-700:],flush=True)
if __name__=="__main__":
    M=prep(); nuis(M); shifts(M); full=tuple(range(6)); lo=lambda Q,K,r=0,lab="fr":[(lab,tuple(x for x in full if x!=o),(o,),Q,K,r) for o in full]
    J=lo(0,0)+lo(2,0)+lo(2,2)+lo(0,2)+lo(2,0,1)+lo(2,3)+lo(3,0)+lo(2,1) if len(sys.argv)<2 else lo(0,0)[:1]+lo(2,2)[:1]
    from multiprocessing import get_context
    with get_context("spawn").Pool(2 if len(sys.argv)<2 else 1) as p:
        for _ in p.imap(jobj,J,chunksize=1): pass
    print("DONE")
