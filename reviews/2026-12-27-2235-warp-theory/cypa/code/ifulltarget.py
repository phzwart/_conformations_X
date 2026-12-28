"""Layers about the original and the balanced common structure, left-out crystal scored with the full intensity likelihood (no quadratic approximation)."""
import os; os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ijoint3 import *
def newton(M,Z,s,x,D_,b,off):
    sh=M["shell"]; ce=L.Cells(np.arange(len(sh)),np.zeros(len(sh),int),Z,np.maximum(s,1e-6),M["cen"],sh,np.array([0]),np.arange(len(sh)),np.array([0]),1,1); _,g,h=L.cell_loglik(x,(D_,b,off.real,off.imag),ce,derivs=2); w=np.maximum(-h,1e-3); return np.clip(g/w,-3,3),w
def one(n):
    M=prep(); R,U=nuis(M); FS=np.asarray(shifts(M)); sh=M["shell"]; tr=tuple(x for x in range(6) if x!=n); o=pickle.load(open(path("fr",tr,"base"),"rb")); F=FitBox(o["F"]); half=np.random.default_rng(8).random(len(sh))<.5; R1=np.c_[R,FS@STR.T]; z=F.z.copy(); bc=np.repeat(F.beta.mean(1)[:,None],5,1); W=o["W"]; Lk=np.linalg.cholesky(KG+1e-6*np.eye(NR))
    for outer in range(3):
        for it in range(5):
            nu=0;de=1/1e2
            for k,m in enumerate(tr): y,w=newton(M,M["Zo"][:,m],M["sZ"][:,m],z,F.D[sh,k],bc[sh,k],(U[:,m]+R1@F.c[k]+FS@W[k])*F.gsc); nu=nu+w*y; de=de+w
            z=z+.8*nu/de
        Fb=FitBox(dict(F.__dict__)); Fb.z=z; Fb.beta=bc; W=fields(M,R1,U,M["Zo"],Fb,tr,FS,R1.shape[1])
    P0,P1=modes(o["W"],2),modes(W,2)
    def e(F_,R_): return float(np.mean([score(F_,M["Zo"][:,n],M["sZ"][:,n],M["obs"][:,n],M,R_,U[:,n],x,y,0)[0] for x,y in((half,~half),(~half,half))]))
    r=dict(old_none=e(F,np.zeros((len(sh),1),complex)),old_rigid=e(F,R),old_strain=e(F,R1),old_modes=e(F,np.c_[R1,FS@P0.T]),new_none=e(Fb,np.zeros((len(sh),1),complex)),new_rigid=e(Fb,R),new_strain=e(Fb,R1),new_modes=e(Fb,np.c_[R1,FS@P1.T]))
    for k in range(4): rg=np.random.default_rng(50*n+k); V=pr(np.array([(Lk@rg.normal(size=(NR,3))).T.ravel() for _ in range(2)])); r["new_rand%d"%k]=e(Fb,np.c_[R1,FS@(np.linalg.qr(V.T)[0]*np.sqrt(NR))])
    return n,r
if __name__=="__main__":
    from multiprocessing import get_context
    with get_context("spawn").Pool(2) as p: r=dict(p.imap(one,range(6)))
    pickle.dump(r,open(OUT/"fulltarget.pkl","wb")); g=lambda a,b:np.array([r[n][a]-r[n][b] for n in range(6)])
    for l,a,b in(("ORIGINAL rigid+B","old_rigid","old_none"),("ORIGINAL stretch","old_strain","old_rigid"),("ORIGINAL modes","old_modes","old_strain"),("BALANCED rigid+B","new_rigid","new_none"),("BALANCED stretch","new_strain","new_rigid"),("BALANCED modes","new_modes","new_strain"),*(("BALANCED random %d"%k,"new_rand%d"%k,"new_strain") for k in range(4)),("balanced vs original, with stretch","new_strain","old_strain"),("balanced vs original, with modes","new_modes","old_modes")): d=g(a,b); print(l,d.round(4).tolist(),"mean %.4f"%d.mean(),"improved",int((d>0).sum()))
