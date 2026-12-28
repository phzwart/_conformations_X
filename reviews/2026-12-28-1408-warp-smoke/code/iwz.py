"""New approach, smoke run. Mac1, 34 crystals, 2.5 A. Displacement in the frame of each molecule, carried into the crystal by its pose and its own recorded cell; derivatives per crystal.
Warp: Gaussian process on Sobol points inside the protein, three lengths (20, 14, 10 A), each level orthogonal to rigid motion, stretch and the coarser levels; one vector per point; no restraints.
Per crystal the warp and stretch are integrated out (Laplace, Gaussian posterior); their covariance is estimated with that uncertainty: variance per level plus shared fields. Density components are in the fit from the start and are kept orthogonal to displacement."""
import os,sys; os.environ["MAC_DMIN"]="2.5"; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from mac import *
from scipy.stats import qmc
LEN=[20*2**(-l/2) for l in range(3)]; DD=OUT/"iw"; DD.mkdir(exist_ok=True); KD=3; KW=2; ZERO=os.environ.get('ZERO')=='1'
XA=np.array([a[4]-CEN[a[0]] for a in AT]); AC=np.array(["AB".index(a[0]) for a in AT]); NA=len(AT)
def fields(draw):
    """columns: fields over all atoms (NA*3), unit rms over the atoms of their molecule; order per molecule rigid 6, stretch 6, then levels"""
    from scipy.spatial import cKDTree
    out=[];lab=[]
    for c in (0,1):
        i=np.where(AC==c)[0]; x=XA[i]; x=x-x.mean(0); n=len(i); vol=n*1.0*18.0; lo,hi=x.min(0)-3,x.max(0)+3; s=qmc.scale(qmc.Sobol(3,seed=100*draw+c).random_base2(13),lo,hi); s=s[cKDTree(x).query(s)[0]<3.]
        rig=[np.tile(e,(n,1)).ravel() for e in np.eye(3)]+[np.cross(e,x).ravel() for e in np.eye(3)]; st=[]
        for a,b in ((0,0),(1,1),(2,2),(0,1),(0,2),(1,2)): E=np.zeros((3,3)); E[a,b]=E[b,a]=1; st.append((x@E).ravel())
        Q=np.linalg.qr(np.array(rig+st).T)[0]; cols=[Q*np.sqrt(n)]; labs=[("rigid",c)]*6+[("stretch",c)]*6; used=0
        for l,r in enumerate(LEN):
            P=int(np.ceil(2*vol/r**3)); g=s[used:used+P]; used+=P; k=lambda a,b:np.exp(-((a[:,None]-b[None])**2).sum(-1)/2/r**2); X=np.kron(k(x,g)@np.linalg.inv(np.linalg.cholesky(k(g,g)+1e-6*np.eye(P))).T,np.eye(3)); X=X-Q@(Q.T@X); X=X-Q@(Q.T@X)
            u,sv,_=np.linalg.svd(X,full_matrices=False); keep=sv>1e-3*sv[0]; Q=np.c_[Q,u[:,keep]]; cols.append(u[:,keep]*sv[keep]/np.sqrt(3.)); labs+=[("level%d"%l,c)]*int(keep.sum())
        B=np.concatenate(cols,1); full=np.zeros((NA*3,B.shape[1]),np.float32); ix=(i[:,None]*3+np.arange(3)).ravel(); full[ix]=B; out.append(full); lab+=labs
    return np.concatenate(out,1),lab
def jac(args):
    """derivative of the normalised structure factor of crystal n, in its own cell and pose, along the model phase, for the fields of each draw"""
    n,draws=args; f=[DD/("J%d_%02d.npy"%(d,n)) for d in draws]
    if all(x.exists() for x in f): return
    M=prep(); H=M["hkl"].astype(float); cell,P=place(IDS[n]); zc=np.load(OUT/"stage1"/(IDS[n]+".npz"))["cell"]; O=np.array(gemmi.UnitCell(*zc).frac.mat.tolist()); u=np.conj(M["phase"])/np.sqrt(M["eps"]*M["Sig"]); q=1/M["dref"]**2/4; els={a[3] for a in AT}; FF={}
    for e in els: c=gemmi.Element(e).it92; FF[e]=sum(a*np.exp(-b*q) for a,b in zip(c.a,c.b))+c.c
    ops=[(np.array(o.rot)/24,np.array(o.tran)/24) for o in GO]; bas=[fields(d)[0] for d in draws]; J=[np.zeros((len(H),b.shape[1]),np.float32) for b in bas]; pre=[]
    for R,t in ops: hR=H@R; pre.append((hR,np.exp(2j*np.pi*(H@t))*u))
    for i0 in range(0,NA,200):
        idx=range(i0,min(NA,i0+200)); X=np.zeros((len(H),len(idx),3),np.float32); f_=np.array([AT[i][6]*FF[AT[i][3]]*np.exp(-AT[i][5]*q) for i in idx]).T
        for c in (0,1):
            m=[k for k,i in enumerate(idx) if AC[i]==c]
            if not m: continue
            Rm,mx,my,_=P["AB"[c]]; pos=np.array([AT[idx[k]][4] for k in m]); fr=((pos-mx)@Rm.T+my)@O.T
            for hR,ph in pre: z=2j*np.pi*f_[:,m]*np.exp(2j*np.pi*(hR@fr.T))*ph[:,None]; s=hR@O@Rm; X[:,m]+=(z.real[:,:,None]*s[:,None]).astype(np.float32)
        for j,b in enumerate(bas): J[j]+=X.reshape(len(H),-1)@b[idx.start*3:idx.stop*3]
    for x,y in zip(f,J): np.save(x,y)
    print("derivatives",n,flush=True)
def fa(S,idx_lev,V,kap2,N,it=8):
    """covariance = variance per level + V V^T, fitted to the second moments S (best values plus posterior covariance); maximum likelihood"""
    d=kap2[idx_lev]; tau=kap2.copy()
    for _ in range(it):
        A=V/d[:,None]; G=np.linalg.inv(np.eye(V.shape[1])+V.T@A); b=(A@G).T; Sa=S@b.T; Saa=G+b@Sa; Vn=np.zeros_like(V)
        for l in range(len(kap2)): j=idx_lev==l; Vn[j]=Sa[j]@np.linalg.inv(Saa)
        V=Vn; R=np.diag(S)-2*(V*Sa).sum(1)+np.einsum("ik,kl,il->i",V,Saa,V); kap2=np.array([max(R[idx_lev==l].mean(),1e-9) for l in range(len(kap2))]); d=kap2[idx_lev]
    return V,kap2
class Prior:
    """covariance of all displacement coefficients"""
    def __init__(s,lab): s.lab=lab; s.rig=np.array([l[0]=="rigid" for l in lab]); s.st=np.array([l[0]=="stretch" for l in lab]); s.w=~(s.rig|s.st); s.lev=np.array([int(l[0][-1]) for l in lab if l[0].startswith("level")]); s.vs=np.full(12,.01**2); s.k2=np.full(3,.005**2); rg=np.random.default_rng(3); s.V=rg.normal(size=(s.w.sum(),KW))*.003
    def cov(s,shared=True,V=None):
        C=np.diag(np.where(s.rig,.1**2,0.)); C[s.st,s.st]=s.vs; i=np.where(s.w)[0]; V=s.V if V is None else V; C[np.ix_(i,i)]=np.diag(s.k2[s.lev])+(V@V.T if shared else 0); return C
def lam_xx(M): return np.c_[tuple((M["shell"]==s)*1. for s in range(NS))]
def fit2(M,J,lab,tr,outer=14,log=None):
    Z=M["Zo"]; sh=M["shell"]; N=len(tr); ob=M["obs"][:,tr]; kap=np.where(M["cen"],1.,.5); n=len(sh); q=len(lab); XX=lam_xx(M); R0=M["R0"]; nr=R0.shape[1]; pri=Prior(lab); U=M["U"]
    z=M["ec"].copy(); g=np.ones(NS); D=np.ones((NS,N)); bt=np.full((NS,N),.03); c0=np.zeros((N,nr)); c=np.zeros((N,q)); A=np.zeros((N,KD)); lam=np.full((NS,KD),1e-3); T=np.zeros((n,KD)); cov=np.zeros((n,1+KD,1+KD)); vP=np.zeros((n,N),np.float32); Jm=sum(J[m] for m in tr)/N; hist=[]
    for it in range(outer):
        gs=g[sh]; OF=np.zeros((n,N),complex)
        for k,m in enumerate(tr): OF[:,k]=(U[:,m]+R0@c0[k]+J[m]@c[k].astype(np.float32))*gs
        for inner in range(3 if it==0 else 1):
            X=np.zeros((n,N)); Ms=np.ones_like(X)
            for k,m in enumerate(tr): x=z+T@A[k]; b=bt[sh,k]*D[sh,k]**2; y,w=newton(M,Z[:,m],M["sZ"][:,m],x,D[sh,k],b,OF[:,k]); X[:,k]=x+y; Ms[:,k]=np.maximum(1/w-kap*bt[sh,k],1e-6)+vP[:,k]
            if it==0 and inner==0: r=np.where(ob,X-z[:,None],0); r=r-r.mean(1,keepdims=True); l,v=np.linalg.eigh(r.T@r); A=v[:,::-1][:,:KD]*np.sqrt(N); A=A-A.mean(0)
            th,cov,bt,A,lam=em(X,Ms,ob,kap,sh,bt,A,lam,12); z=th[:,0]; T=th[:,1:]
            # density orthogonal to every displacement (weights: mean precision)
            wb=(ob/(Ms+kap[:,None]*bt[sh])).mean(1); B=(np.c_[Jm,R0.real].astype(float))*gs[:,None]; G=B.T@(wb[:,None]*B); T=T-B@np.linalg.solve(G+1e-6*np.diag(np.diag(G)),B.T@(wb[:,None]*T))
        g=np.array([(z[sh==s]*M["ec"][sh==s]).sum()/(M["ec"][sh==s]**2).sum() for s in range(NS)]); gs=g[sh]; C=pri.cov(); L_=np.linalg.cholesky(C+1e-14*np.eye(q)); S=np.zeros((q,q)); dD=np.zeros_like(D); cn=np.zeros_like(c); c0n=np.zeros_like(c0); ev=0; share=[]
        for k,m in enumerate(tr):
            o=ob[:,k]; Jg=J[m]*gs[:,None].astype(np.float32); y,w=newton(M,Z[:,m],M["sZ"][:,m],z+T@A[k],D[sh,k],bt[sh,k]*D[sh,k]**2,(U[:,m]+R0@c0[k]+J[m]@c[k].astype(np.float32))*gs); w=np.where(o,1/(1/w+cov[:,0,0]),0); y2=y+Jg@c[k].astype(np.float32); Nu=np.c_[XX*(z+T@A[k])[:,None],R0.real*gs[:,None],T]; n0=Nu.shape[1]; sw=np.sqrt(w).astype(np.float32); Bj=Jg*sw[:,None]; Bn=Nu*sw[:,None]; Gn=Bn.T@Bn+np.diag(np.r_[np.full(NS+nr,1e-6),np.ones(KD)]); Gc=Bn.T@Bj; H=(Bj.T@Bj).astype(float)-Gc.T@np.linalg.solve(Gn,Gc); ys=y2*sw; bn=Bn.T@ys; bn[-KD:]+=0; h=Bj.T@ys-Gc.T@np.linalg.solve(Gn,bn)
            I_=np.eye(q)+L_.T@H@L_; ch=np.linalg.cholesky(I_); Li=np.linalg.solve(ch,L_.T); Pn=Li.T@Li; cn[k]=Pn@h; S+=Pn/N; vP[:,k]=((Jg@Li.T.astype(np.float32))**2).sum(1); e=np.linalg.solve(Gn,bn-Gc@cn[k]); dD[:,k]=e[:NS]; c0n[k]=e[NS:NS+nr]+0; gam=np.linalg.eigvalsh(I_)-1; share.append(((gam/(1+gam)).sum(),(gam>1).sum()))
        cn-=cn.mean(0); c=cn; c0=c0+c0n-c0n.mean(0); dD-=dD.mean(1,keepdims=True); D=D*(1+np.clip(dD,-.1,.1)); S+=c.T@c/N; pri.vs=np.maximum(np.diag(S)[pri.st],1e-9); i=np.where(pri.w)[0]
        if it in (3,7): u_,s_,v_=np.linalg.svd(c[:,i],full_matrices=False); pri.V=v_[:KW].T*s_[:KW]/np.sqrt(N); rs=c[:,i]-(u_[:,:KW]*s_[:KW])@v_[:KW]; dg=np.diag(S)[i]-(pri.V**2).sum(1); pri.k2=np.array([max(dg[pri.lev==l].mean(),1e-9) for l in range(3)])
        pri.V,pri.k2=fa(S[np.ix_(i,i)],pri.lev,pri.V,pri.k2,N)
        hist.append((np.sqrt(pri.vs).mean(),*np.sqrt(pri.k2),*np.sqrt(np.linalg.eigvalsh(pri.V.T@pri.V)[::-1]*3/(2*NA))));
        if log and (it%3==2 or it==outer-1): print(log,"round",it,"stretch sd %.4f"%hist[-1][0],"levels",np.round(np.sqrt(pri.k2),4).tolist(),"shared",np.round(hist[-1][4:],4).tolist(),"resolved directions per crystal %.1f, effective %.1f of %d"%(np.mean([s[1] for s in share]),np.mean([s[0] for s in share]),q),"density var %.2e"%lam.sum(1).mean(),flush=True)
    return Box(z=z,T=T,A=A,D=D,bt=bt,c=c,c0=c0,g=g,lam=lam,cov=cov,gsc=g[sh],tr=list(tr),pri=pri,hist=hist,share=share)
def score2(M,F,n,Jn,C,K,U,iters=7):
    """left-out crystal: coefficients under the learned prior from one half of the reflections, predictive intensity likelihood on the other half with their uncertainty"""
    sh=M["shell"]; ob=M["obs"][:,n]; half=np.random.default_rng(8).random(len(sh))<.5; Zn,sn=M["Zo"][:,n],M["sZ"][:,n]; T=F.T[:,:K]; gs=F.gsc; Un=U*gs; XX=lam_xx(M); R0=M["R0"]; nr=R0.shape[1]; kap=np.where(M["cen"],1.,.5); act=np.diag(C)>0; Jg=Jn[:,act]*gs[:,None].astype(np.float32); q=act.sum(); L_=np.linalg.cholesky(C[np.ix_(act,act)]+1e-14*np.eye(q)) if q else np.zeros((0,0)); E=[];Cs=[]
    for a_,b_ in ((half,~half),(~half,half)):
        r=np.nonzero(a_&ob)[0]; e=np.nonzero(b_&ob)[0]; D=np.ones(NS); be=np.full(NS,.02); c0=np.zeros(nr); c=np.zeros(q); a=np.zeros(K); vv=F.cov[:,0,0].copy()
        for it in range(iters):
            x=F.z+T@a; off=Un+(R0@c0)*gs+Jg@c.astype(np.float32); y,w=newton(M,Zn,sn,x,D[sh],be[sh],off); w=1/(1/w+vv); Nu=np.c_[XX*x[:,None],R0.real*gs[:,None],T][r]; sw=np.sqrt(w[r]); Bn=Nu*sw[:,None]; Gn=Bn.T@Bn+np.diag(np.r_[np.full(NS+nr,1e-6),np.ones(K)]); ys=(y[r]+Jg[r]@c.astype(np.float32))*sw; bn=Bn.T@ys; bn[NS+nr:]-=a
            if q: Bj=(Jg[r]*sw[:,None].astype(np.float32)); Gc=Bn.T@Bj; X_=np.linalg.solve(Gn,Gc); H=(Bj.T@Bj).astype(float)-Gc.T@X_; I_=np.eye(q)+L_.T@H@L_; Li=np.linalg.solve(np.linalg.cholesky(I_),L_.T); c=Li.T@(Li@(Bj.T@ys-X_.T@bn)); dn=np.linalg.solve(Gn,bn-Gc@c)
            else: dn=np.linalg.solve(Gn,bn)
            st=1. if it else .7; D*=1+np.clip(dn[:NS],-.3,.3)*st; c0+=st*dn[NS:NS+nr]; a+=st*dn[NS+nr:]
            if it in (1,4,iters-1):
                vv=F.cov[:,0,0]+((np.diagonal(F.cov,axis1=1,axis2=2)[:,1:1+K]@a**2) if K else 0)+(((Jg@Li.T.astype(np.float32))**2).sum(1) if q else 0)
            if it in (0,2,4,iters-1):
                x=F.z+T@a; off=Un+(R0@c0)*gs+Jg@c.astype(np.float32); gd=np.exp(np.linspace(-1.6,1.6,9)*(1 if it<4 else .35)); lv=np.array([np.bincount(sh[r],loglik(M,Zn,sn,x,None,D[sh],np.maximum(be*f,1e-6)[sh]+D[sh]**2*vv,off.real,off.imag,r,True),NS) for f in gd]); be=np.maximum(be*gd[lv.argmax(0)],1e-6)
        E.append(loglik(M,Zn,sn,x,np.sqrt(np.maximum(vv,1e-12)),D[sh],be[sh],off.real,off.imag,e).mean()); Cs.append((c,a.copy()))
    return float(np.mean(E)),Cs
def layers(M,F,n,Jn):
    P=F.pri; e={}; Cf=P.cov(); C0=np.zeros_like(Cf); R=np.diag(np.where(P.rig,.1**2,0.)); S=R.copy(); S[P.st,P.st]=P.vs; Wl=P.cov(shared=False); rg=np.random.default_rng(1000+n); V=rg.normal(size=P.V.shape)*np.sqrt(P.k2[P.lev])[:,None]; V*=np.sqrt((P.V**2).sum(0)/(V**2).sum(0)); U=M["U"][:,n]
    for name,C,K,u in (("scale and B",C0,0,U*0),("rigid, common cell",R,0,U*0),("rigid, own cell",R,0,U),("stretch",S,0,U),("warp, own",Wl,0,U),("warp, shared",Cf,0,U),("warp, random shared",P.cov(V=V),0,U),("density",Cf,KD,U),("density, no warp",S,KD,U),("density, scale and B",C0,KD,U*0)): e[name],q=score2(M,F,n,Jn,C,K,u)
    return e
N=34; FOLDS=np.array_split(np.random.default_rng(0).permutation(N),6)
def run(job):
    d,k=job; f=DD/("%s%d_%s.pkl"%("z" if ZERO else "r",d,k))
    if f.exists(): return
    try:
        t0=time.time(); M=prep(); M['U']=M['U']*(0 if ZERO else 1); lab=fields(d)[1]; J={n:np.load(DD/("J%d_%02d.npy"%(d,n)),mmap_mode="r") for n in range(N)}; te=[] if k=="all" else FOLDS[k].tolist(); tr=[i for i in range(N) if i not in te]; F=fit2(M,J,lab,tr,log="draw %d fold %s"%(d,k),outer=int(os.environ.get("OUTER","16"))); print("draw",d,"fold",k,"fit %.0fs"%(time.time()-t0),flush=True); E={}
        for n in te: E[n]=layers(M,F,n,np.asarray(J[n])); print(IDS[n],"%.0fs"%(time.time()-t0),{a:round(v,4) for a,v in E[n].items()},flush=True)
        pickle.dump(dict(F=F,E=E,te=te,tr=tr,lab=lab),open(f,"wb"))
    except Exception: import traceback; print("FAILED",job,traceback.format_exc()[-1500:],flush=True)
if __name__=="__main__":
    from multiprocessing import get_context
    t0=time.time()
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(stage1,IDS,chunksize=1): pass
    M=prep(); b,lab=fields(0); from collections import Counter; print("reflections",len(M["ec"]),"atoms",NA,"columns",len(lab),Counter(lab),"%.0fs"%(time.time()-t0),flush=True)
    draws=[0,1]
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(jac,[(n,draws) for n in range(N)],chunksize=1): pass
    print("derivatives done %.0fs"%(time.time()-t0),flush=True)
    jobs=([(0,"all")]+[(0,k) for k in range(6)]) if ZERO else [(0,"all"),(1,"all")]+[(0,k) for k in range(6)]+[(1,k) for k in range(6)]
    if len(sys.argv)>1: jobs=jobs[:int(sys.argv[1])]
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(run,jobs,chunksize=1): pass
    print("DONE %.0fs"%(time.time()-t0))
