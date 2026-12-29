
"""Free log-likelihood by layer. Fields, loadings and all numbers per crystal come from working reflections. Free reflections (same 510 in all crystals) are only scored.
(1) series: a free intensity of crystal n is predicted from the other 33 crystals' measurements of that reflection, moved into the state of crystal n.
(2) model: predicted from the shared atomic model alone."""
import os,sys,pickle,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import mw
from mw import *
LAY=["scale","rigid","stretch","warp","B","density","warp random","B random","density random"]
_c={}
def load():
    if _c: return _c
    M=prep(); q=pickle.load(open(OUT/"joint_work.pkl","rb")); lab,J=mw.setup(0); _c.update(M=M,F=q["F"],fr=q["fr"],lab=q["lab"],J=J); return _c
def columns(name,seed):
    d=load(); F=d["F"]; R=F.fx[F.isr]; oth=F.fx[~F.isr]; S=oth[:-1]; mo=oth[-1:]; rg=np.random.default_rng(seed); t=[l[0] for l in d["lab"]]
    def rnd(V,s2,ix): l=np.array([int(t[i][-1]) for i in ix]); x=rg.normal(size=V.shape)*np.sqrt(s2[l])[:,None]; return x*np.sqrt((V**2).sum(0)/(x**2).sum(0))
    k=len(t); E=lambda ix:np.eye(k)[:,ix]; P=[];v=[]
    def add(p,s): P.append(p); v.extend(s)
    def fld(V,ix): p=np.zeros((k,V.shape[1])); p[ix]=V; return p
    base=name.split()[0]; ran="random" in name; o=["scale","rigid","stretch","warp","B","density"].index(base)
    if o>=1: add(E(R),[.1**2]*len(R))
    if o>=2: add(E(S),F.vs[:-1].tolist())
    if o>=3: add(fld(rnd(F.V[0],F.s2[0],F.wi) if ran and base=="warp" else F.V[0],F.wi),[1.]*F.V[0].shape[1])
    if o>=4: add(E(mo),[F.vs[-1]]); add(fld(rnd(F.V[1],F.s2[1],F.bi) if ran and base=="B" else F.V[1],F.bi),[1.]*F.V[1].shape[1])
    A=None
    if o>=5: A=F.A.copy(); A=rg.normal(size=A.shape)*A.std(0) if ran else A; A=A-A.mean(0)
    return (np.concatenate(P,1) if P else np.zeros((k,0))),np.array(v),A
def run(a):
    name,seed=a; t0=time.time(); d=load(); M,F,fr=d["M"],d["F"],d["fr"]; P,v,A=columns(name,seed); q=P.shape[1]; n=len(fr); sh=M["shell"]; ob=M["obs"]; kap=np.where(M["cen"],1.,.5); XX=lam_xx(M); R0=M["R0"]; nr=R0.shape[1]; Jr=[(d["J"][m]@P.astype(np.float32)).astype(float) for m in range(N)]
    c=np.zeros((N,q)); c0=np.zeros((N,nr)); D=np.ones((NS,N)); be=np.full((NS,N),.004); z=M["ec"].copy(); lam=F.lam[sh]; wk=~fr; Aa=A if A is not None else np.zeros((N,0)); K=Aa.shape[1]; G=np.c_[np.ones(N),Aa]; th=np.zeros((n,1+K)); th[:,0]=z
    gd0=np.exp(np.linspace(-1.6,1.6,9)); IT=10
    for it in range(IT+1):
        g=np.array([(th[wk&(sh==s),0]*M["ec"][wk&(sh==s)]).sum()/(M["ec"][wk&(sh==s)]**2).sum() for s in range(NS)]); gs=g[sh]; off=[(R0@c0[m]+Jr[m]@c[m])*gs for m in range(N)]; X=np.zeros((n,N)); W=np.zeros((n,N))
        for m in range(N): x=th@G[m]; y,w=newton(M,M["Zo"][:,m],M["sZ"][:,m],x,D[sh,m],be[sh,m],off[m]); X[:,m]=x+y; W[:,m]=np.where(ob[:,m],w,0)
        # posterior of common value (and density) from all crystals, then each crystal taken out
        Pm=np.einsum("mk,hm,ml->hkl",G,W,G); Pm[:,0,0]+=1e-3
        if K: Pm[:,range(1,K+1),range(1,K+1)]+=1/lam
        bm=(W*X)@G; th=np.linalg.solve(Pm,bm[:,:,None])[:,:,0]; mu=np.zeros((n,N)); va=np.zeros((n,N))
        for m in range(N): Pl=Pm-W[:,m,None,None]*np.outer(G[m],G[m]); cl=np.linalg.inv(Pl); tl=np.einsum("hkl,hl->hk",cl,bm-(W[:,m]*X[:,m])[:,None]*G[m]); mu[:,m]=tl@G[m]; va[:,m]=np.einsum("k,hkl,l->h",G[m],cl,G[m])
        if it==IT: break
        for m in range(N):
            x=mu[:,m]; r=np.nonzero(wk&ob[:,m])[0]; y,w=newton(M,M["Zo"][:,m],M["sZ"][:,m],x,D[sh,m],be[sh,m]+D[sh,m]**2*va[:,m],off[m]); B=np.c_[XX*x[:,None],R0.real*gs[:,None],Jr[m]*gs[:,None]][r]; pr_=np.r_[np.full(NS+nr,1e-6),1/v if q else []]; cur=np.r_[np.zeros(NS+nr),c[m]]; H=B.T@(w[r][:,None]*B)+np.diag(pr_); st=np.linalg.solve(H,B.T@(w[r]*y[r])-pr_*cur)*(.7 if it==0 else 1.); D[:,m]*=1+np.clip(st[:NS],-.1,.1); c0[m]+=st[NS:NS+nr]; c[m]+=st[NS+nr:]
        c-=c.mean(0); c0-=c0.mean(0); D/=D.mean(1,keepdims=True)
        gd=gd0 if it<5 else np.exp(np.linspace(-.35,.35,9))
        for m in range(N):
            r=np.nonzero(wk&ob[:,m])[0]; o_=(R0@c0[m]+Jr[m]@c[m])*gs; lv=np.array([np.bincount(sh[r],loglik(M,M["Zo"][:,m],M["sZ"][:,m],mu[:,m],None,D[sh,m],np.maximum(be[:,m]*f,1e-6)[sh]+D[sh,m]**2*va[:,m],o_.real,o_.imag,r,True),NS) for f in gd]); be[:,m]=np.maximum(be[:,m]*gd[lv.argmax(0)],1e-6)
    LF=np.full((n,N),np.nan); LM=np.full((n,N),np.nan)
    for m in range(N):
        r=np.nonzero(ob[:,m])[0]; o_=off[m]; LF[r,m]=loglik(M,M["Zo"][:,m],M["sZ"][:,m],mu[:,m],np.sqrt(np.maximum(va[:,m],1e-12)),D[sh,m],be[sh,m],o_.real,o_.imag,r)
        if K==0:      # shared atomic model alone: scale and error per shell from working reflections
            rw=np.nonzero(wk&ob[:,m])[0]; dd=np.ones(NS); bb=np.full(NS,.05); u=o_/gs; f=lambda dd,bb,r:loglik(M,M["Zo"][:,m],M["sZ"][:,m],M["ec"],None,dd[sh],bb[sh],u.real,u.imag,r,True)
            for w_ in (.3,.15,.07,.03,.015,.007,.003):
                for _ in range(2):
                    e=np.linspace(-1,1,7); L_=np.array([np.bincount(sh[rw],f(dd*(1+.3*w_*k),bb,rw),NS) for k in e]); dd=dd*(1+.3*w_*e[L_.argmax(0)]); L_=np.array([np.bincount(sh[rw],f(dd,bb*np.exp(3*w_*k),rw),NS) for k in e]); bb=bb*np.exp(3*w_*e[L_.argmax(0)])
            LM[r,m]=f(dd,bb,r)
    print(name,seed,"%.0fs"%(time.time()-t0),"free per reflection: series %.4f model %.4f | working %.4f"%(np.nanmean(LF[fr]),np.nanmean(LM[fr]) if K==0 else np.nan,np.nanmean(LF[~fr])),"error %.5f"%np.median(be),flush=True)
    pickle.dump(dict(LF=LF,LM=LM,c=c,be=be,D=D,fr=fr,sh=sh),open(OUT/("free_%s_%d.pkl"%(name.replace(" ","-"),seed)),"wb"))
if __name__=="__main__":
    from multiprocessing import get_context
    jobs=[(l,0) for l in ("scale","rigid","stretch","warp","B","density")]+[(l,s) for s in ((0,1,2) if os.environ.get("RAND")=="1" else ()) for l in LAY[6:7]]
    with get_context("spawn").Pool(2) as p: [None for _ in p.imap(run,jobs)]
    print("DONE",flush=True)
