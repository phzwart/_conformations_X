"""Is the gain of the density components a repair of the common mean? The mean is re-estimated with one shared error per shell for all crystals (balanced mean); gains on the left-out crystal follow."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ijoint3 import *
M=prep(); R0,U=nuis(M); FS=np.asarray(shifts(M)); sh=M["shell"]; full=tuple(range(6)); half=np.random.default_rng(8).random(len(sh))<.5
def newton(Z,s,x,D_,b,off): ce=L.Cells(np.arange(len(sh)),np.zeros(len(sh),int),Z,np.maximum(s,1e-6),M["cen"],sh,np.array([0]),np.arange(len(sh)),np.array([0]),1,1); _,g,h=L.cell_loglik(x,(D_,b,off.real,off.imag),ce,derivs=2); w=np.maximum(-h,1e-3); return np.clip(g/w,-3,3),w
def lin(y,w,N,C):
    e=np.zeros(len(y)); co=[]
    for x,t in((half,~half),(~half,half)):
        def fit(A): s=w[x][:,None]*A[x]; G=A[x].T@s; return np.linalg.solve(G+1e-7*np.eye(len(G))*np.trace(G)/len(G),s.T@y[x])
        A=np.c_[N,C]; b0,b1=fit(N),fit(A); r0=y[t]-N[t]@b0; r1=y[t]-A[t]@b1; v=(w[t]*r0**2).mean(); e[t]=w[t]*(r0**2-r1**2)/2/v; co.append(b1[N.shape[1]:])
    return e.mean(),np.mean(co,0)
out=[]
for n in full:
    tr=tuple(x for x in full if x!=n); o=pickle.load(open(path("fr",tr,"Q2_K0"),"rb")); F=FitBox(o["F"]); F3=FitBox(pickle.load(open(path("fr",tr,"Q2_K3"),"rb"))["F"]); R2=np.c_[R0,FS@STR.T,FS@o["Phi"].T]; z=F.z.copy(); be=F.beta.copy(); zb=z.copy(); bc=np.repeat(be.mean(1)[:,None],5,1)
    for it in range(8):      # balanced mean: common beta per shell
        nu=0;de=1/1e2
        for k,m in enumerate(tr):
            off=(U[:,m]+R2@F.c[k])*F.gsc; y,w=newton(M["Zo"][:,m],M["sZ"][:,m],zb,F.D[sh,k],bc[sh,k],off); nu=nu+w*y; de=de+w
        zb=zb+.8*nu/de
        # moment update of the shared error
    v=o["lo"][n]; c=np.mean([x[2] for x in v],0); D_=np.mean([x[3] for x in v],0)[sh]; b=np.mean([x[4] for x in v],0)[sh]; off=(U[:,n]+R2@c)*F.gsc; y,w=newton(M["Zo"][:,n],M["sZ"][:,n],z,D_,b,off); w=1/(1/w+F.cov[:,0,0]); X=np.zeros((len(sh),10)); X[np.arange(len(sh)),sh]=z; N=np.c_[X,R2.real*F.gsc[:,None]]; T=F3.T/F3.gsc[:,None]*F.gsc[:,None]; d=(zb-z)[:,None]
    a,ca=lin(y,w,N,T); q,cq=lin(y,w,N,d); j,cj=lin(y,w,N,np.c_[d,T]); r2=1-np.linalg.lstsq(np.c_[N,T],d[:,0],rcond=None)[1]/((d[:,0])**2).sum()
    out.append((a,q,j)); print(WT6[n],"error estimate per training crystal",dict(zip([WT6[i] for i in tr],np.round(be.mean(0),4).tolist())),"| rms change of mean %.3f"%np.sqrt((d**2).mean()),"| gain: 3 components %.4f, balanced mean alone %.4f (coef %.2f), both %.4f"%(a,q,cq[0],j),"| share of the mean change inside the components %.2f"%r2[0],flush=True)
print("MEAN components %.4f balanced mean %.4f both %.4f"%tuple(np.mean(out,0)))
print("simulated, no density change: gain of 3 components per left-out crystal")
import glob
for n in full:
    tr=tuple(x for x in full if x!=n)
    try: g=[np.mean([v[0] for v in pickle.load(open(path(l,tr,"Q0_K3"),"rb"))["lo"][n]])-np.mean([v[0] for v in pickle.load(open(path(l,tr,"Q0_K0"),"rb"))["lo"][n]]) for l in("fr","null0")]; print(WT6[n],"real %.4f simulated %.4f"%tuple(g))
    except FileNotFoundError: print(WT6[n],"pending")
