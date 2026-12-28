"""PPCA on frame-corrected data, intensity likelihood throughout (phridge primitives, repo untouched).
Per crystal, taken out first: position and tilt (own cell, own placement, then 6 refitted parameters), B (overall, anisotropic, and B-proportional), scale (per resolution shell).
E_nh ~ CN(D_ns (z_h + a_n.t_h + u_nh + sum_p c_np R_ph), beta_ns). R_p = first-order effect of each nuisance on the model.
The components t are kept orthogonal to every R_p, so they cannot carry motion, B or scale."""
import os; os.environ["OMP_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from icross import *
import phridge.contrib.intensity_ll.low_rank_series as L
from phridge.contrib.intensity_ll.mli import log_likelihood_normal
NS=NSH
def nuis(M):
    f=OUT/"nuis.pkl"
    if f.exists(): return pickle.load(open(f,"rb"))
    X,tag,RS,name=pickle.load(open(OUT/"design.pkl","rb")); H=M["hkl"].astype(int); cell=gemmi.UnitCell(*dat["3K0N"]["cell"]); O=np.array(cell.frac.mat.tolist()); s2=1/M["dref"]**2; q=s2/4; root=np.sqrt(M["eps"]*M["Sig"]); u=np.conj(M["phase"])/root; cm=np.mean([a[4] for a in A0],0)
    FF={e:sum(a*np.exp(-b*q) for a,b in zip(gemmi.Element(e).it92.a,gemmi.Element(e).it92.b))+gemmi.Element(e).it92.c for e in {a[3] for a in A0}}; ops=[(np.array(o.rot)/24,np.array(o.tran)/24) for o in GO]; T=np.zeros((3,len(H)),complex); W_=np.zeros((3,len(H)),complex); B0=np.zeros(len(H),complex); Bg=np.zeros(len(H),complex)
    for a in A0:
        x=O@a[4]; e=FF[a[3]]*np.exp(-a[5]*q); f0=0; d=0
        for R,t in ops: hR=H@R; z=e*np.exp(2j*np.pi*(hR@x+H@t)); f0=f0+z; d=d+2j*np.pi*(hR@O).T*z
        T+=d; r=a[4]-cm
        for k in range(3): W_[k]+=(np.cross(np.eye(3)[k],r)[:,None]*d).sum(0)/15
        B0+=-q*f0; Bg+=-q*f0*(a[5]-20)
    s=M["s_cart"]; ec=M["ec"].astype(complex); R=np.array([*(T*u),*(W_*u),B0*u*5,Bg*u*.2,-(s[:,0]**2-s2/3)*ec*2,-(s[:,1]**2-s2/3)*ec*2]).T   # A, A at 15 A, 5 A^2 steps
    U=np.zeros((len(H),8),complex); ids=WT6+MUT
    for n,p in enumerate(ids):     # own cell and own placement: known offset from the common frame
        z=np.load(OUT/"stage1"/(p+".npz")); ix={tuple(h):i for i,h in enumerate(z["hkl"].tolist())}; j=np.array([ix.get(tuple(h),-1) for h in H.tolist()]); k=j>=0; fm=z["fc"]+z["k_sol"]*np.exp(-z["b_sol"]/z["d"]**2/4)*z["fmask"]; v=np.zeros(len(H),complex); v[k]=fm[j[k]]
        best=max(((np.real(v*np.exp(1j*np.pi*(H@np.array(o)))*np.conj(M["phase"])).sum(),o) for o in itertools_product())); v=v*np.exp(1j*np.pi*(H@np.array(best[1]))); U[:,n]=np.where(k,v*u,0)
    m=U[:,:6].mean(1); U=np.where(U==0,0,U-m[:,None]); pickle.dump((R,U),open(f,"wb")); return R,U
def itertools_product():
    import itertools; return itertools.product((0,1),repeat=3)
class Offs:      # makes phridge's scale update see |x+u|
    def __init__(s,ur,ui): s.ur,s.ui=ur,ui
    def __enter__(s): s.o=L._x; L._x=lambda z,T,A,c:np.sqrt((s.o(z,T,A,c)+s.ur)**2+s.ui**2+1e-10); return s
    def __exit__(s,*a): L._x=s.o
def fitc(M,Z,cols,K,R,U,outer=3):
    cols=list(cols); N=len(cols); cen,sh=M["cen"],M["shell"]; cells=L.Cells.build(Z[:,cols],M["sZ"][:,cols],M["obs"][:,cols],cen,sh); sg=M["sigma_g"][sh]; z0=sg*M["ec"]; vz=np.maximum(np.where(cen,1-sg**2,.5*(1-sg**2)),1e-4); D=np.minimum(M["rho"],.99)[:,cols].copy(); be=1-D**2; c=np.zeros((N,R.shape[1])); g=sg_unit=np.ones(NS); Us=U[:,cols].copy(); g=np.ones(NS)
    def off():
        w=(Us+R@c.T)*(g[sh][:,None]*sg[:,None]); return w.real[cells.h,cells.n],w.imag[cells.h,cells.n]
    def sc(): a,b=off(); return D[cells.shell,cells.n],be[cells.shell,cells.n],a,b
    def scale(z,T,A):
        nonlocal D,be,g
        a,b=off()
        with Offs(a,b): D,be,gm=L._scale_update(z,T,A,D,be,cells,NS)
        g=g*gm; return z*gm[sh],T*gm[sh][:,None],gm
    def move(z,T,A):
        nonlocal c
        x=L._x(z,T,A,cells); S=sc(); _,gr,hh=L.cell_loglik(x,S,cells,derivs=2); w=np.maximum(-hh,1e-3); r=np.clip(gr/w,-3,3); sc_=(g[sh]*sg)[cells.h]; dc=np.zeros_like(c)
        for n in range(N):
            k=cells.n==n; P=R.real[cells.h[k]]*sc_[k][:,None]; dc[n]=np.linalg.solve((P*w[k][:,None]).T@P+1e-6*np.eye(P.shape[1]),P.T@(w[k]*r[k]))
        dc-=dc.mean(0); c=c+dc; return np.abs(dc).max()
    def purge(z,T,A):    # take motion/B out of the components; hand it to the crystals' own parameters
        nonlocal c
        P=R.real*(g[sh]*sg)[:,None]; w=1/np.maximum(np.bincount(sh,(T**2).sum(1),NS)/np.bincount(sh,minlength=NS),1e-6)[sh]; G=np.linalg.solve((P*w[:,None]).T@P,(P*w[:,None]).T@T); c=c+A@G.T; return T-P@G
    z=z0.copy(); T0,Ae=np.zeros((len(z),0)),np.zeros((N,0))
    for _ in range(4):
        for _ in range(2): z,_,_=L._theta_step(z,T0,Ae,sc(),cells,z0,vz,np.ones(NS),sh)
        mv=move(z,T0,Ae); z,_,_=scale(z,T0,Ae)
    T,A=L.init_series(cells,z,sc(),K,NS)
    if K: T=purge(z,T,A)
    lam=np.array([max(float(np.mean(T[sh==s]**2)) if K else 1.,1e-4) for s in range(NS)])
    for it in range(outer):
        S=sc()
        for _ in range(3):
            z,T,f=L._theta_step(z,T,A,S,cells,z0,vz,lam,sh)
            if K: A=L._a_step(z,T,A,S,cells); z,T,A=L._constrain(z,T,A)
        if K: T=purge(z,T,A)
        mv=move(z,T,A); cov=L._laplace_cov(z,T,A,sc(),cells,vz,lam,sh)
        if K: lam=np.array([max(float(np.mean((T[sh==s]**2).sum(1)+np.trace(cov[sh==s][:,1:,1:],axis1=1,axis2=2))/K),1e-5) for s in range(NS)])
        if it<outer-1:
            z,T,gm=scale(z,T,A); lam=lam*gm**2 if K else lam
    S=sc(); z,T,_=L._theta_step(z,T,A,S,cells,z0,vz,lam,sh); 
    if K: T=purge(z,T,A)
    cov=L._laplace_cov(z,T,A,sc(),cells,vz,lam,sh); F=L.orthogonalise(L.SeriesFit(z,T,A,D,be,lam,z0,vz,cov)); F.c=c; F.gsc=(g[sh]*sg); return F
def score(F,Zn,sZn,ob,M,R,un,fit,ev,K,it=60):
    """left-out crystal: scale, noise, motion, B and coefficients from one half of its reflections; predictive score on the other half"""
    import torch as t; T_=lambda v:t.as_tensor(np.asarray(v)); th=T_(F.theta()[:,:1+K]); cov=T_(F.cov[:,:1+K,:1+K]); sh=M["shell"]; uu,ww=np.polynomial.hermite.hermgauss(9); sc=F.gsc
    def pack(m): r=np.nonzero(m&ob)[0]; return r,T_(Zn[r]),T_(np.maximum(sZn[r],1e-6)),T_(M["cen"][r]),T_(sh[r]),T_((un[r]*sc[r]).real),T_((un[r]*sc[r]).imag),T_(R.real[r]*sc[r][:,None]),T_(R.imag[r]*sc[r][:,None])
    lD=t.zeros(NS,dtype=t.float64,requires_grad=True); lb=t.full((NS,),-5.,dtype=t.float64,requires_grad=True); a=t.zeros(K,dtype=t.float64,requires_grad=True); c=t.zeros(R.shape[1],dtype=t.float64,requires_grad=True)
    def pred(d):
        r,Z,s,cc,q,ur,ui,Rr,Ri=d; v=t.cat([t.ones(1,dtype=t.float64),a*.1]) if K else t.ones(1,dtype=t.float64); m=th[r]@v; sd=t.sqrt(t.clamp(t.einsum("j,ijk,k->i",v,cov[r],v),min=1e-12)); D=t.exp(lD[q]*.1); b=t.exp(lb[q]); ur=ur+Rr@(c*.01); ui=ui+Ri@(c*.01); s2=D*D+b; sA=(D/t.sqrt(s2)).clamp(1e-4,.99995); o=[]
        for x_,w_ in zip(uu,ww): o.append(log_likelihood_normal(t.sqrt((m+np.sqrt(2)*sd*x_+ur)**2+ui**2+1e-10),sA,Z/s2,s/s2,cc)-t.log(s2)+np.log(w_/np.sqrt(np.pi)))
        return t.logsumexp(t.stack(o,1),1)
    df,de=pack(fit),pack(ev); P=[p for p in(lD,lb,c,a) if p.numel()]; op=t.optim.LBFGS(P,max_iter=it,line_search_fn="strong_wolfe")
    def cl(): op.zero_grad(); l=-pred(df).mean(); l.backward(); return l
    op.step(cl)
    with t.no_grad(): e=float(pred(de).mean())
    return e,(a.detach().numpy()*.1).copy(),(c.detach().numpy()*.01).copy(),t.exp(lD*.1).detach().numpy(),t.exp(lb).detach().numpy()
def job(a):
    lab,tr,te,K=a; f=OUT/"fr"/("%s_%s_K%d.pkl"%(lab,"".join(map(str,tr)),K))
    if f.exists(): return
    try:
        t0=time.time(); M=prep(); R,U=nuis(M); Z=M["Zo"] if not lab.startswith("plant") else pickle.load(open(OUT/(lab+"_Z.pkl"),"rb"))["Z"]; F=fitc(M,Z,tr,K,R,U); r=dict(tr=tr,te=te,K=K,z=F.z,T=F.T,A=F.A,D=F.D,beta=F.beta,lam=F.lam,c=F.c,gsc=F.gsc,covT=np.diagonal(F.cov,axis1=1,axis2=2),cov=F.cov.astype(np.float32),lo={})
        half=np.random.default_rng(8).random(len(F.z))<.5
        for n in te:
            Zn,s,ob=(Z[:,n],M["sZ"][:,n],M["obs"][:,n]); v=[score(F,Zn,s,ob,M,R,U[:,n],x,y,K) for x,y in((half,~half),(~half,half))]; o=[]
            for q in v:    # what the crystal shows beyond the mean, with its own motion, B and scale removed
                D_,b=q[3][M["shell"]],q[4][M["shell"]]; off=(U[:,n]+R@q[2])*F.gsc; x=F.theta()@np.r_[1,q[1]]; ce=L.Cells(np.arange(len(x)),np.zeros(len(x),int),Zn,np.maximum(s,1e-6),M["cen"],M["shell"],np.array([0]),np.arange(len(x)),np.array([0]),1,1); _,g,h=L.cell_loglik(x,(D_,b,off.real,off.imag),ce,derivs=2); w=np.maximum(-h,1e-3); pv=np.einsum("j,ijk,k->i",np.r_[1,q[1]],F.cov,np.r_[1,q[1]]); o.append(dict(a=q[1],c=q[2],y=(np.clip(g/w,-3,3)+F.T@q[1]).astype(np.float32),w=(1/(1/w+pv)).astype(np.float32),ev=q[0],beta=q[4]))
            r["lo"][n]=o
        pickle.dump(r,open(f,"wb")); print(lab,tr,"K",K,"%.0fs"%(time.time()-t0),{n:(round(np.mean([q["ev"] for q in o]),4),np.round([q["a"] for q in o],2).tolist()) for n,o in r["lo"].items()},"motion max shift %.3f tilt %.3f"%(abs(F.c[:,:3]).max(),np.degrees(abs(F.c[:,3:6]).max()/15)),flush=True)
    except Exception as e:
        import traceback; print("FAILED",a,traceback.format_exc()[-400:],flush=True)
if __name__=="__main__":
    (OUT/"fr").mkdir(exist_ok=True); M=prep(); R,U=nuis(M); print("own-frame offsets, % of amplitude",(100*np.sqrt((abs(U)**2).mean(0)/(M["ec"]**2).mean())).round(1).tolist(),"in phase",(100*np.sqrt((U.real**2).mean(0)/(M["ec"]**2).mean())).round(1).tolist(),flush=True)
    full=tuple(range(6)); J=[("fr",tuple(x for x in full if x!=o),(o,),K) for K in(0,1,2,3) for o in full]+[("fr",full,(),K) for K in(1,2)]
    if len(sys.argv)>1: J=J[:1]
    from multiprocessing import get_context
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(job,J,chunksize=1): pass
    print("DONE")
