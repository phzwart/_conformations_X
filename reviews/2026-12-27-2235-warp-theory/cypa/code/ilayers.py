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

# One decomposition about a balanced mean; every layer is learned on five native crystals and scored on the sixth, coefficients from one half of its reflections, score on the other half.
def pred(y,w,A):
    r=np.zeros(len(y))
    for x,t in((half,~half),(~half,half)): s=w[x][:,None]*A[x]; G=A[x].T@s; r[t]=y[t]-A[t]@np.linalg.solve(G+1e-7*np.eye(len(G))*np.trace(G)/len(G),s.T@y[x])
    return r
Phi0=pickle.load(open(OUT/"decomp.pkl","rb"))["Phi"][:2]; Lk=np.linalg.cholesky(KG+1e-6*np.eye(NR)); rg=np.random.default_rng(3); G=[];RN=[];PH=[];SH_=[]
R1=np.c_[R0,FS@STR.T]
names=["rigid motion and B","uniform stretch","two shared modes","three density components"]
for n in full:
    tr=tuple(x for x in full if x!=n); o=pickle.load(open(path("fr",tr,"base"),"rb")); F=FitBox(o["F"]); F3=FitBox(pickle.load(open(path("fr",tr,"Q2_K3"),"rb"))["F"]); z=F.z.copy(); bc=np.repeat(F.beta.mean(1)[:,None],5,1); W=o["W"]
    for outer in range(3):
        for it in range(5):
            nu=0;de=1/1e2
            for k,m in enumerate(tr):
                off=(U[:,m]+R1@F.c[k]+FS@W[k])*F.gsc; y,w=newton(M["Zo"][:,m],M["sZ"][:,m],z,F.D[sh,k],bc[sh,k],off); nu=nu+w*y; de=de+w
            z=z+.8*nu/de
        Fb=FitBox(dict(F.__dict__)); Fb.z=z; Fb.beta=bc; W=fields(M,R1,U,M["Zo"],Fb,tr,FS,R1.shape[1])
    Phi=modes(W,2); PH.append(Phi)
    q=pickle.load(open(path("fr",tr,"Q2_K0"),"rb"))["lo"][n]; D_=np.mean([x[3] for x in q],0)[sh]; b=np.mean([x[4] for x in q],0)[sh]; c=np.mean([x[2] for x in q],0)[:R1.shape[1]]; off=(U[:,n]+R1@c)*F.gsc; y,w=newton(M["Zo"][:,n],M["sZ"][:,n],z,D_,b,off); w=1/(1/w+F.cov[:,0,0]); g=F.gsc[:,None]; y=y+(R1.real*g)@c
    X=np.zeros((len(sh),10)); X[np.arange(len(sh)),sh]=z; cols=[X,R0.real*g,(FS@STR.T).real*g,(FS@Phi.T).real*g,F3.T/F3.gsc[:,None]*g]; A=None; r=[]
    for C in cols: A=C if A is None else np.c_[A,C]; r.append(pred(y,w,A))
    v=(w*r[-1]**2).mean(); chi=[(w*x**2).mean()/v for x in r]; gain=-np.diff(chi)/2; B3=np.c_[tuple(cols[:3])]; rn=[]
    for k in range(20): V=pr(np.array([(Lk@rg.normal(size=(NR,3))).T.ravel() for _ in range(2)])); Q=np.linalg.qr(V.T)[0].T*np.sqrt(NR); rn.append((chi[2]-(w*pred(y,w,np.c_[B3,(FS@Q.T).real*g])**2).mean()/v)/2)
    # modes added after the density components instead of before
    al=(( w*pred(y,w,np.c_[B3,cols[4]])**2).mean()/v-chi[4])/2
    meas=(M["sZ"][:,n]/np.maximum(2*np.sqrt(np.maximum(M["Zo"][:,n],.05)),.45))**2*2; G.append(gain); RN.append(rn); SH_.append([(w*(r[2]**2-r[3]**2)/2/v)[sh==s].mean() for s in range(10)])
    print(WT6[n],"gains",dict(zip(names,gain.round(4).tolist())),"| modes: random mean %.4f max %.4f | modes after density %.4f"%(np.mean(rn),max(rn),al),"| share of removable misfit",(gain/gain.sum()).round(2).tolist(),flush=True)
G=np.array(G); RN=np.array(RN); print("MEAN",dict(zip(names,G.mean(0).round(4).tolist())),"crystals improved",(G>0).sum(0).tolist(),"random modes mean %.4f max of 20 draw means %.4f"%(RN.mean(),RN.mean(0).max())); print("modes gain by shell",np.mean(SH_,0).round(4).tolist())
un=lambda V:np.linalg.qr(V.T)[0].T
print("overlap of the re-estimated mode pair with the pair in the paper",[round(float(((un(p)@un(Phi0).T)**2).sum()/2),2) for p in PH],"between left-out sets",[round(float(((un(PH[i])@un(PH[j]).T)**2).sum()/2),2) for i in range(6) for j in range(i)])
pickle.dump(dict(G=G,RN=RN,PH=PH,names=names),open(OUT/"layers.pkl","wb"))
g=[]
for n in full:
    tr=tuple(x for x in full if x!=n); g.append([np.mean([v[0] for v in pickle.load(open(path(l,tr,"Q0_K3"),"rb"))["lo"][n]])-np.mean([v[0] for v in pickle.load(open(path(l,tr,"Q0_K0"),"rb"))["lo"][n]]) for l in("fr","null0")])
print("three density components, real and simulated without density change",np.round(g,4).tolist(),"mean",np.mean(g,0).round(4).tolist())
