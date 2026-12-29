"""Low-rank warp and low-rank B field. Mac1, 34 crystals, 2.5 A, common cell.
B of atom i in crystal n = B_i exp(beta_n(x_i)); beta_n = sum over KB shared scalar fields x one number per crystal, on the same Sobol points and levels (20, 14, 10 A, 2.5 points per length) as the warp.
The fields are orthogonal over the atoms to a constant (one factor on all B) and to 1/B (one B added to all), which stay with the overall terms of each crystal; the difference between the two molecules has a number of its own.
Order: scale and overall B, rigid motion, stretch, warp, B field. These converge without density. Density components are added last, to what is left, with all fields frozen, and are kept orthogonal to every column before them."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import lr
from lr import *
D0=OUT/"lr"; DD=OUT/"bf"; DD.mkdir(exist_ok=True); KW=int(os.environ.get("KW","3")); KB=int(os.environ.get("KB","3")); BAT=np.array([a[5] for a in AT])
def bfields(draw):
    f=DD/("S%d.npz"%draw)
    if f.exists(): z=np.load(f,allow_pickle=True); return z["B"],[tuple(x) for x in z["lab"].tolist()]
    con=np.where(AC==0,1.,-1.); base=np.c_[np.ones(NA),1/BAT]; q0=np.linalg.qr(base)[0]; con=con-q0@(q0.T@con); con/=np.sqrt((con**2).mean()); out=[con[:,None]]; lab=[("molecule",2)]; Qall=np.linalg.qr(np.c_[base,con])[0]
    for c in (0,1):
        i=np.where(AC==c)[0]; x=XA[i]; x=x-x.mean(0); n=len(i); T=cKDTree(x); lo,hi=x.min(0)-3,x.max(0)+3; s=qmc.scale(qmc.Sobol(3,seed=100*draw+c).random_base2(13),lo,hi); ins=T.query(s)[0]<3.; V=np.prod(hi-lo)*ins.mean(); s=s[ins]; Q=np.linalg.qr(np.c_[np.ones(n),1/BAT[i]])[0]; used=0
        for l,r in enumerate(LEN):
            P=int(np.ceil(V/(r/PER)**3)); g=s[used:used+P]; used+=P; k=lambda a,b:np.exp(-((a[:,None]-b[None])**2).sum(-1)/2/r**2); w,U=np.linalg.eigh(k(g,g)); q=w>1e-8*w[-1]; X=k(x,g)@U[:,q]/np.sqrt(w[q]); X=X-Q@(Q.T@X); X=X-Q@(Q.T@X); u,sv,_=np.linalg.svd(X,full_matrices=False); kp=sv>CUT*sv[0]; u,sv=u[:,kp],sv[kp]; Q=np.c_[Q,u]; full=np.zeros((NA,int(kp.sum()))); full[i]=u*sv*np.sqrt(n/(sv**2).sum()); out.append(full); lab+=[("blevel%d"%l,c)]*int(kp.sum())
    B=np.concatenate(out,1).astype(np.float32); np.savez(f,B=B,lab=np.array(lab,object)); return B,lab
def bjac(a):
    """derivative of the normalised structure factor along the model phase, for the scalar fields of log B"""
    n,draws=a; f=[DD/("JB%d_%02d.npy"%(d,n)) for d in draws]
    if all(x.exists() for x in f): return
    M=prep(); H=M["hkl"].astype(float); cell,P=place(IDS[n]); zc=np.load(OUT/"stage1"/(IDS[n]+".npz"))["cell"]; O=np.array(gemmi.UnitCell(*zc).frac.mat.tolist()); u=np.conj(M["phase"])/np.sqrt(M["eps"]*M["Sig"]); q=1/M["dref"]**2/4; FF={}
    for e in {a[3] for a in AT}: c=gemmi.Element(e).it92; FF[e]=sum(a*np.exp(-b*q) for a,b in zip(c.a,c.b))+c.c
    ops=[(np.array(o.rot)/24,np.array(o.tran)/24) for o in GO]; bas=[bfields(d)[0] for d in draws]; J=[np.zeros((len(H),b.shape[1]),np.float32) for b in bas]
    for i0 in range(0,NA,300):
        idx=np.arange(i0,min(NA,i0+300)); X=np.zeros((len(H),len(idx)),np.float32); f_=np.array([-q*AT[i][5]*AT[i][6]*FF[AT[i][3]]*np.exp(-AT[i][5]*q) for i in idx]).T
        for c in (0,1):
            m=np.where(AC[idx]==c)[0]
            if not len(m): continue
            Rm,mx,my,_=P["AB"[c]]; fr=((np.array([AT[idx[k]][4] for k in m])-mx)@Rm.T+my)@O.T; s=0
            for R,t in ops: s=s+np.exp(2j*np.pi*((H@R)@fr.T))*np.exp(2j*np.pi*(H@t))[:,None]
            X[:,m]=(f_[:,m]*s*u[:,None]).real
        for j,b in enumerate(bas): J[j]+=X@b[idx]
    for x,y in zip(f,J): np.save(x,y)
def setup(d):
    la=fields(d)[1]; lb=bfields(d)[1]; lab=la+lb; J={n:np.concatenate([np.load(D0/("J%d_%02d.npy"%(d,n))),np.load(DD/("JB%d_%02d.npy"%(d,n)))],1) for n in range(N)}; return lab,J
def rows(lab):
    t=[l[0] for l in lab]; fx=np.array([i for i,x in enumerate(t) if x in ("rigid","stretch","molecule")]); wi=np.array([i for i,x in enumerate(t) if x.startswith("level")]); bi=np.array([i for i,x in enumerate(t) if x.startswith("blevel")]); return t,fx,wi,bi
def fit4(M,J,lab,tr,outer=12,kd=3,last=6,log=None):
    Z=M["Zo"]; sh=M["shell"]; N=len(tr); ob=M["obs"][:,tr]; kap=np.where(M["cen"],1.,.5); n=len(sh); XX=lam_xx(M); R0=M["R0"]; nr=R0.shape[1]; t,fx,wi,bi=rows(lab); isr=np.array([t[i]=="rigid" for i in fx]); nf=len(fx); blk=[(wi,KW,np.array([int(t[i][-1]) for i in wi])),(bi,KB,np.array([int(t[i][-1]) for i in bi]))]; K=KW+KB; sl=[slice(0,KW),slice(KW,K)]; cr=[wi]*KW+[bi]*KB; off=np.r_[0,np.cumsum([len(r) for r in cr])]
    vs=np.array([.01**2 if t[i]=="stretch" else .05**2 for i in fx])[~isr]; s2=[np.full(3,.005**2),np.full(3,.05**2)]; V=None; z=M["ec"].copy(); g=np.ones(NS); D=np.ones((NS,N)); bt=np.full((NS,N),.03); c0=np.zeros((N,nr)); c=np.zeros((N,len(lab))); A=np.zeros((N,0)); lam=np.zeros((NS,0)); T=np.zeros((n,0)); cov=np.zeros((n,1,1)); vP=np.zeros((n,N),np.float32); Jm=sum(J[m] for m in tr)/N; Pq=np.zeros((len(lab),nf+K)); Pq[fx,np.arange(nf)]=1; snap=None
    for it in range(outer+last):
        gs=g[sh]; OF=np.zeros((n,N),complex)
        for k,m in enumerate(tr): OF[:,k]=(R0@c0[k]+J[m]@c[k].astype(np.float32))*gs
        if it==outer: snap=Box(z=z.copy(),T=np.zeros((n,0)),cov=cov.copy(),gsc=gs.copy(),D=D.copy(),bt=bt.copy())
        for inner in range(3 if it in (0,outer) else 1):
            X=np.zeros((n,N)); Ms=np.ones_like(X)
            for k,m in enumerate(tr): x=z+T@A[k]; b=bt[sh,k]*D[sh,k]**2; y,w=newton(M,Z[:,m],M["sZ"][:,m],x,D[sh,k],b,OF[:,k]); X[:,k]=x+y; Ms[:,k]=np.maximum(1/w-kap*bt[sh,k],1e-6)+vP[:,k]
            if it==outer and inner==0: r=np.where(ob,X-z[:,None],0); r=r-r.mean(1,keepdims=True); l,v=np.linalg.eigh(r.T@r); A=v[:,::-1][:,:kd]*np.sqrt(N); A=A-A.mean(0); lam=np.full((NS,kd),1e-3)
            th,cov,bt,A,lam=em(X,Ms,ob,kap,sh,bt,A,lam,12); z=th[:,0]; T=th[:,1:]
            if T.shape[1]: wb=(ob/(Ms+kap[:,None]*bt[sh])).mean(1); Bq=(np.c_[Jm,R0.real].astype(float))*gs[:,None]; G=Bq.T@(wb[:,None]*Bq); T=T-Bq@np.linalg.solve(G+1e-6*np.diag(np.diag(G)),Bq.T@(wb[:,None]*T))
        g=np.array([(z[sh==s]*M["ec"][sh==s]).sum()/(M["ec"][sh==s]**2).sum() for s in range(NS)]); gs=g[sh]; HH=[];hh=[];aux=[]; kn=T.shape[1]
        for k,m in enumerate(tr):
            o=ob[:,k]; Jg=J[m]*gs[:,None].astype(np.float32); y,w=newton(M,Z[:,m],M["sZ"][:,m],z+T@A[k],D[sh,k],bt[sh,k]*D[sh,k]**2,(R0@c0[k]+J[m]@c[k].astype(np.float32))*gs); w=np.where(o,1/(1/w+cov[:,0,0]),0); Nu=np.c_[XX*(z+T@A[k])[:,None],R0.real*gs[:,None],T]; sw=np.sqrt(w).astype(np.float32); Bj=Jg*sw[:,None]; Bn=Nu*sw[:,None]; Gn=Bn.T@Bn+np.diag(np.r_[np.full(NS+nr,1e-6),np.ones(kn)]); Gc=Bn.T@Bj; ys=(y+Jg@c[k].astype(np.float32))*sw; S_=np.linalg.solve(Gn,Gc); HH.append((Bj.T@Bj).astype(float)-Gc.T@S_); hh.append((Bj.T@ys).astype(float)-S_.T@(Bn.T@ys)); aux.append((Gn,Gc,Bn.T@ys))
        pf=np.where(isr,1/.1**2,0.); pf[~isr]=1/vs
        if V is None:
            pd=np.zeros(len(lab)); pd[fx]=pf
            for (r_,_,l_),s_ in zip(blk,s2): pd[r_]=1/s_[l_]
            F_=np.array([np.linalg.solve(H+np.diag(pd),h) for H,h in zip(HH,hh)]); F_-=F_.mean(0); V=[]
            for b,(r_,k_,l_) in enumerate(blk): u,s,v=np.linalg.svd(F_[:,r_],full_matrices=False); V.append(v[:k_].T*s[:k_]/np.sqrt(N)); s2[b]=np.array([max((V[b][l_==l]**2).mean(),1e-9) for l in range(3)])
        E1=np.zeros((N,nf+K)); E2=np.zeros((N,nf+K,nf+K)); prn=lambda:np.diag(np.r_[pf,np.ones(K)])
        def load():
            for (r_,k_,l_),v,s in zip(blk,V,sl): Pq[np.ix_(r_,np.arange(nf+s.start,nf+s.stop))]=v
        for sub in range(5 if it<outer else 0):
            load()
            for k in range(N): Cc=np.linalg.inv(Pq.T@HH[k]@Pq+prn()); E1[k]=Cc@(Pq.T@hh[k]); E2[k]=Cc
            E1-=E1.mean(0); E2=E2+np.einsum("ni,nj->nij",E1,E1); vs=np.maximum(np.diagonal(E2.mean(0))[:nf][~isr],1e-9); pf[~isr]=1/vs; big=np.zeros((off[-1],off[-1])); rhs=np.zeros(off[-1])
            for a in range(K):
                rhs[off[a]:off[a+1]]=sum(hh[k][cr[a]]*E1[k][nf+a]-HH[k][np.ix_(cr[a],fx)]@E2[k][:nf,nf+a] for k in range(N))
                for b in range(a+1): x=sum(E2[k][nf+a,nf+b]*HH[k][np.ix_(cr[a],cr[b])] for k in range(N)); big[off[a]:off[a+1],off[b]:off[b+1]]=x; big[off[b]:off[b+1],off[a]:off[a+1]]=x.T
            pv=np.concatenate([1/s2[0][blk[0][2]]]*KW+[1/s2[1][blk[1][2]]]*KB); Iv=np.linalg.inv(big+np.diag(pv)); sol=Iv@rhs; dv=np.diag(Iv); V=[np.array([sol[off[a]:off[a+1]] for a in range(s.start,s.stop)]).T for s in sl]; vv=[np.array([dv[off[a]:off[a+1]] for a in range(s.start,s.stop)]).T for s in sl]
            for b,(r_,k_,l_) in enumerate(blk):
                s2[b]=np.array([max((V[b][l_==l]**2+vv[b][l_==l]).mean(),1e-12) for l in range(3)]); Ca=E2[:,nf:,nf:].mean(0)[sl[b],sl[b]]; V[b]=V[b]@np.linalg.cholesky(Ca); u,s,v=np.linalg.svd(V[b],full_matrices=False); V[b]=u*s
        load(); Cv=[]
        for k in range(N): Cc=np.linalg.inv(Pq.T@HH[k]@Pq+prn()); E1[k]=Cc@(Pq.T@hh[k]); Cv.append(Cc)
        E1=E1-E1.mean(0); c=E1@Pq.T; dD=np.zeros_like(D); c0n=np.zeros_like(c0)
        for k,m in enumerate(tr): Gn,Gc,bn=aux[k]; e=np.linalg.solve(Gn,bn-Gc@c[k]); dD[:,k]=e[:NS]; c0n[k]=e[NS:NS+nr]; Jr=(J[m]@Pq.astype(np.float32))*gs[:,None].astype(np.float32); vP[:,k]=np.einsum("hi,ij,hj->h",Jr,Cv[k],Jr)
        c0=c0+c0n-c0n.mean(0); dD-=dD.mean(1,keepdims=True); D=D*(1+np.clip(dD,-.1,.1))
        if log and it in (3,7,outer-1,outer+last-1): print(log,"round",it,"stretch %.4f molecule B %.4f"%(np.sqrt(vs[:-1].mean()),np.sqrt(vs[-1])),"warp",np.sqrt((V[0]**2).sum(0)).round(5).tolist(),"B field",np.sqrt((V[1]**2).sum(0)).round(4).tolist(),"level sd",[np.sqrt(x).round(5).tolist() for x in s2],"error %.4f"%np.median(bt),"density",lam.mean(0).round(6).tolist(),flush=True)
    # order the density components by variance
    if T.shape[1]:
        u,s,v=np.linalg.svd(T,full_matrices=False); T=u*s; A=A@v.T; Rv=np.eye(1+T.shape[1]); Rv[1:,1:]=v; cov=np.einsum("ab,hbc,dc->had",Rv,cov,Rv)
    return Box(z=z,T=T,A=A,D=D,bt=bt,c=c,c0=c0,g=g,lam=lam,cov=cov,gsc=g[sh],tr=list(tr),V=V,al=E1[:,nf:nf+KW],be=E1[:,nf+KW:],mol=E1[:,nf-1],vs=vs,s2=s2,isr=isr,snap=snap,wi=wi,bi=bi,fx=fx)
def layers4(M,F,n,Jn):
    e={}; t=None; R=F.fx[F.isr]; oth=F.fx[~F.isr]; S=oth[:-1]; mo=oth[-1:]; rg=np.random.default_rng(1000+n); W=Jn[:,F.wi]; Bc=Jn[:,F.bi]; U0=np.zeros(len(Jn),complex); lw=LW; lb=LB; L=F.snap
    def rnd(V,s2,l): x=rg.normal(size=V.shape)*np.sqrt(s2[l])[:,None]; return x*np.sqrt((V**2).sum(0)/(x**2).sum(0))
    Vb=rnd(F.V[1],F.s2[1],lb); shp=M["shell"]; Tr=np.array([[np.sqrt((F.T[shp==s,j]**2).mean()) for j in range(F.T.shape[1])] for s in range(NS)])[shp]*rg.normal(size=F.T.shape); FR=Box(**F.__dict__); FR.T=Tr
    def sc(name,G,kw=0,mol=False,kb=0,K=0,rig=True,st=True,vb=None):
        cols=[];v=[]
        if rig: cols.append(Jn[:,R]); v+=[.1**2]*len(R)
        if st: cols.append(Jn[:,S]); v+=F.vs[:-1].tolist()
        if kw: cols.append(W@F.V[0][:,:kw].astype(np.float32)); v+=[1.]*kw
        if mol: cols.append(Jn[:,mo]); v+=[F.vs[-1]]
        if kb: cols.append(Bc@(F.V[1] if vb is None else vb)[:,:kb].astype(np.float32)); v+=[1.]*kb
        X=np.concatenate(cols,1).astype(np.float32) if cols else np.zeros((len(Jn),1),np.float32); e[name],_=score2(M,G,n,X,np.diag(v) if cols else np.zeros((1,1)),K,U0)
    sc("scale and B",L,rig=False,st=False); sc("rigid",L,st=False); sc("stretch",L)
    for k in range(1,KW+1): sc("warp %d"%k,L,k)
    sc("molecule B",L,KW,True)
    for k in range(1,KB+1): sc("B field %d"%k,L,KW,True,k)
    sc("B field random",L,KW,True,KB,vb=Vb); sc("B field, no warp",L,0,True,KB)
    for k in range(1,F.T.shape[1]+1): sc("density %d"%k,F,KW,True,KB,k)
    sc("density random",FR,KW,True,KB,F.T.shape[1]); sc("no density, last fit",F,KW,True,KB); sc("density, no B field",F,KW,False,0,F.T.shape[1]); return e
LW=LB=None
def run4(job):
    global LW,LB
    d,k=job; f=DD/("k%d%d_d%d_%s.pkl"%(KW,KB,d,k))
    if f.exists(): return
    try:
        t0=time.time(); M=prep(); M["U"]=M["U"]*0; lab,J=setup(d); t,fx,wi,bi=rows(lab); LW=np.array([int(t[i][-1]) for i in wi]); LB=np.array([int(t[i][-1]) for i in bi]); te=[] if k=="all" else FOLDS[k].tolist(); tr=[i for i in range(N) if i not in te]; F=fit4(M,J,lab,tr,log="draw %d fold %s"%(d,k)); print("draw",d,"fold",k,"fit %.0fs"%(time.time()-t0),flush=True); E={}
        for n in te: E[n]=layers4(M,F,n,J[n]); print(IDS[n],"%.0fs"%(time.time()-t0),{a:round(v,4) for a,v in E[n].items()},flush=True)
        pickle.dump(dict(F=F,E=E,te=te,tr=tr,lab=lab),open(f,"wb"))
    except Exception: import traceback; print("FAILED",job,traceback.format_exc()[-1800:],flush=True)
if __name__=="__main__":
    from multiprocessing import get_context
    from collections import Counter
    t0=time.time(); dr=[0,1]
    for d in dr: lb=bfields(d)[1]; print("draw",d,"B columns",len(lb),dict(Counter(l[0] for l in lb)),"B of atoms %.1f to %.1f"%(BAT.min(),BAT.max()),flush=True)
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(bjac,[(n,dr) for n in range(N)],chunksize=1): pass
    print("derivatives done %.0fs"%(time.time()-t0),flush=True)
    # check against exact structure factors
    M=prep(); H=[tuple(h) for h in M["hkl"].tolist()]; cell,P=place(IDS[0]); cell=gemmi.UnitCell(*np.load(OUT/"stage1"/(IDS[0]+".npz"))["cell"]); u=np.conj(M["phase"])/np.sqrt(M["eps"]*M["Sig"]); at0=[tuple(a) for a in AT]; JB=np.load(DD/"JB0_00.npy"); Bs,lb=bfields(0)
    def Fx(b): AT[:]=[(a[0],a[1],a[2],a[3],a[4],a[5]*np.exp(b[i]),a[6]) for i,a in enumerate(at0)]; fc=fcalc(cell,P)[0]; AT[:]=at0; return np.array([fc[h] for h in H])*u
    f0=Fx(np.zeros(NA))
    for j in (0,3,20,60,100): num=((Fx(.02*Bs[:,j])-Fx(-.02*Bs[:,j]))/.04).real; print("  check",lb[j],"r %.5f slope %.4f"%(np.corrcoef(num,JB[:,j])[0,1],(num@JB[:,j])/(JB[:,j]@JB[:,j])),"| first order against exact at rms 0.2: relative error %.3f"%(np.linalg.norm((Fx(.2*Bs[:,j])-f0).real-.2*JB[:,j])/np.linalg.norm(.2*JB[:,j])),flush=True)
    J0=np.load(D0/"J0_00.npy"); q=lambda X:np.linalg.qr(X)[0]; s=np.linalg.svd(q(J0.astype(float)).T@q(JB[:,1:].astype(float)),compute_uv=False)**2; print("overlap of B columns with all displacement columns in the data: mean %.2f, chance %.2f"%(s.mean(),J0.shape[1]/len(J0)),flush=True)
    jobs=[(0,"all"),(1,"all")]+[(0,k) for k in range(6)]
    if len(sys.argv)>1: jobs=jobs[:int(sys.argv[1])]
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(run4,jobs,chunksize=1): pass
    print("DONE %.0fs"%(time.time()-t0))
