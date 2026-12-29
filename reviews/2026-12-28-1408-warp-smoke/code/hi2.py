"""Beyond 2.5 A, step 2. Fields frozen as fitted at 20 to 2.5 A on the other crystals; numbers of a left-out crystal from its reflections to 2.5 A alone; prediction of its reflections from 2.5 to 1.6 A.
Fitted beyond 2.5 A, the same for every layer: scale per shell, overall B, B-proportional, axial term and error per shell, on one half of the unseen reflections; score on the other half. The common structure beyond 2.5 A comes from the other crystals with no correction applied.
Density components have no value beyond 2.5 A by themselves: they are built there from the other crystals with the density numbers learned to 2.5 A, and tested with the number of the left-out crystal. Reference: the same with the numbers shuffled over the crystals."""
import os,sys,inspect; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import mw
from mw import *
DH=HERE/"d1.6"; LAY=["scale and B","rigid","stretch","warp","molecule B","B field","random warp","random B field"]; exec(inspect.getsource(iw.score2).replace("def score2","def coef").replace("for a_,b_ in ((half,~half),(~half,half))","for a_,b_ in ((half|True,half),)").replace("Cs.append((c,a.copy()))","Cs.append((c,a.copy(),be.copy(),D.copy()))"))
def high(): return pickle.load(open(DH/"high.pkl","rb"))
def folds():
    """fields per fold: frozen, and random ones of the same size per level"""
    o=[]
    for k in range(6):
        P=pickle.load(open(DM/("k33_d0_%d.pkl"%k),"rb")); F=P["F"]; lab=P["lab"]; t=[l[0] for l in lab]; rg=np.random.default_rng(50+k); R=[]
        for V,s2,i in zip(F.V,F.s2,(F.wi,F.bi)): l=np.array([int(t[j][-1]) for j in i]); x=rg.normal(size=V.shape)*np.sqrt(s2[l])[:,None]; R.append(x*np.sqrt((V**2).sum(0)/(x**2).sum(0)))
        o.append((P,R))
    return o
def basis():
    B=fields(0)[0]; Bb=bfields(0)[0]; nd=B.shape[1]; FO=folds(); F0=FO[0][0]["F"]; lab=FO[0][0]["lab"]; fd=[i for i in F0.fx if i<nd]; fb=[i-nd for i in F0.fx if i>=nd]
    U=np.concatenate([B[:,fd]]+[B[:,F.wi]@v.astype(np.float32) for P,R in FO for F in (P["F"],) for v in (F.V[0],R[0])],1); S=np.concatenate([Bb[:,fb]]+[Bb[:,F.bi-nd]@v.astype(np.float32) for P,R in FO for F in (P["F"],) for v in (F.V[1],R[1])],1); return U,S
def cols(n):
    f=DH/("K%02d.npz"%n)
    if f.exists(): return
    M=high(); H=M["hkl"].astype(float); U,S=basis(); _,P=place(IDS[n]); zc=np.load(DH/"stage1"/(IDS[n]+".npz"))["cell"]; O=np.array(gemmi.UnitCell(*zc).frac.mat.tolist()); u=np.conj(M["phase"])/np.sqrt(M["eps"]*M["Sig"]); q=1/M["dref"]**2/4; FF={}
    for e in {a[3] for a in AT}|{"O"}: c=gemmi.Element(e).it92; FF[e]=sum(a*np.exp(-b*q) for a,b in zip(c.a,c.b))+c.c
    ops=[(np.array(o.rot)/24,np.array(o.tran)/24) for o in GO]; K=np.zeros((len(H),U.shape[1])); KS=np.zeros((len(H),S.shape[1])); B0=np.zeros(len(H)); Bp=np.zeros(len(H)); mb=BAT.mean()
    for c in (0,1):
        Rm,mx,my,_=P["AB"[c]]; ia=np.where(AC==c)[0]
        for i0 in range(0,len(ia),200):
            m=ia[i0:i0+200]; f_=np.array([AT[i][6]*FF[AT[i][3]]*np.exp(-AT[i][5]*q) for i in m]).T; fr=((X0_[m]-mx)@Rm.T+my)@O.T; s0=0
            for R,t in ops:
                hR=H@R; z=f_*np.exp(2j*np.pi*(hR@fr.T))*(np.exp(2j*np.pi*(H@t))*u)[:,None]; g=hR@O@Rm; s0=s0+z.real; w=-2*np.pi*z.imag
                for a in range(3): K+=g[:,a:a+1]*(w@U[m*3+a])
            KS+=-q[:,None]*(s0@(BAT[m][:,None]*S[m])); B0+=-q*s0.sum(1); Bp+=-q*(s0@(BAT[m]-mb))
    L=ride()@U.astype(float); wb=np.array([a[5] for a in WAT]); wo=np.array([a[6] for a in WAT]); w0=XW@FRC.T; fw=FF["O"][:,None]*np.exp(-q[:,None]*wb)*wo
    for R,t in ops:
        hR=H@R; z=fw*np.exp(2j*np.pi*(hR@w0.T))*(np.exp(2j*np.pi*(H@t))*u)[:,None]; g=hR@FRC; w=-2*np.pi*z.imag
        for a in range(3): K+=g[:,a:a+1]*(w@L[a::3])
    np.savez(f,K=K.astype(np.float32),S=KS.astype(np.float32),B0=B0,Bp=Bp)
def nuis(M,k): s=M["s_cart"]; return np.c_[k["B0"]*3,k["Bp"]*.3,-(s[:,2]**2-(s**2).sum(1)/3)*M["ec"]*2]
def pred(k,c,f,F,nd,rnd=(0,0)):
    """predicted change from the full vector of numbers c = (rigid and stretch 24, warp 3, molecule B, B field 3)"""
    return k["K"][:,:24]@c[:24]+k["K"][:,24+6*f+3*rnd[0]:27+6*f+3*rnd[0]]@c[24:27],k["S"][:,0]*c[27]+k["S"][:,1+6*f+3*rnd[1]:4+6*f+3*rnd[1]]@c[28:31]
def train(M,ks,tr,off,A,rounds=4):
    """common structure (and components for fixed numbers A) of the unseen reflections from the training crystals"""
    sh=M["shell"]; n=len(sh); Nt=len(tr); ob=M["obs"][:,tr]; kap=np.where(M["cen"],1.,.5); XX=lam_xx(M); z=M["ec"].copy(); D=np.ones((NS,Nt)); bt=np.full((NS,Nt),.03); g=np.ones(NS); c0=np.zeros((Nt,3)); R=[nuis(M,ks[m]) for m in tr]; K=A.shape[1]; T=np.zeros((n,K)); cz=np.zeros(n); lam=np.full((NS,K),1e-4)
    for it in range(rounds):
        gs=g[sh]; X=np.zeros((n,Nt)); Ms=np.ones_like(X); Y=[]
        for k,m in enumerate(tr): x=z+T@A[k]; of=(off[k]+R[k]@c0[k])*gs; y,w=newton(M,M["Zo"][:,m],M["sZ"][:,m],x,D[sh,k],bt[sh,k]*D[sh,k]**2,of+0j); X[:,k]=x+y; Ms[:,k]=np.maximum(1/w-kap*bt[sh,k],1e-6); Y.append((y,w))
        th,cov,bt,lam=emA(X,Ms,ob,kap,sh,bt,A,lam); z=th[:,0]; T=th[:,1:]; cz=cov[:,0,0]; g=np.array([(z[sh==s]*M["ec"][sh==s]).sum()/(M["ec"][sh==s]**2).sum() for s in range(NS)])
        if it==rounds-1: break
        dD=np.zeros_like(D); dc=np.zeros_like(c0)
        for k in range(Nt): y=X[:,k]-(z+T@A[k]); w=np.where(ob[:,k],1/(Ms[:,k]+kap*bt[sh,k]+cz),0); Bn=np.c_[XX*(z+T@A[k])[:,None],R[k]*g[sh][:,None]]; e=np.linalg.solve((Bn*w[:,None]).T@Bn+1e-6*np.eye(NS+3),(Bn*w[:,None]).T@y); dD[:,k]=e[:NS]; dc[k]=e[NS:]
        c0+=dc-dc.mean(0); dD-=dD.mean(1,keepdims=True); D*=1+np.clip(dD,-.1,.1)
    return Box(z=z,T=T,cov=cov,gsc=g[sh],lam=lam,bt=bt,X=X,Ms=Ms,ob=ob)
def emA(X,Ms,ob,kap,sh,bt,A,lam,it=12):
    for _ in range(it):
        kb=kap[:,None]*bt[sh]; V=kb+Ms; th,cov,G=post(X,V,ob,A,lam[sh]); r=X-th@G.T; gc=np.einsum("nk,hkl,nl->hn",G,cov,G,optimize=True); Ed=(kb/V)**2*(r**2+gc)+kb*Ms/V; e=np.where(ob,Ed/kap[:,None],0); bt=np.maximum(np.array([(e[sh==s].sum(0)+20*e[sh==s].sum()/ob[sh==s].sum())/(ob[sh==s].sum(0)+20) for s in range(NS)]),1e-6); lam=np.array([np.maximum((th[sh==q][:,1:]**2+np.diagonal(cov,axis1=1,axis2=2)[sh==q][:,1:]).mean(0),1e-9) for q in range(NS)]) if A.shape[1] else lam
    return th,cov,bt,lam
def test(M,G,n,R,off,a=None,iters=6):
    """left-out crystal beyond 2.5 A: only scale, overall B, axial and error are fitted, on one half; likelihood on the other"""
    sh=M["shell"]; ob=M["obs"][:,n]; half=np.random.default_rng(8).random(len(sh))<.5; Zn,sn=M["Zo"][:,n],M["sZ"][:,n]; gs=G.gsc; XX=lam_xx(M); x=G.z+(G.T@a if a is not None else 0); vv=G.cov[:,0,0]+(np.diagonal(G.cov,axis1=1,axis2=2)[:,1:]@a**2 if a is not None else 0); lp=np.full(len(sh),np.nan); bes=[]
    for a_,b_ in ((half,~half),(~half,half)):
        r=np.nonzero(a_&ob)[0]; e=np.nonzero(b_&ob)[0]; D=np.ones(NS); be=np.full(NS,.02); c0=np.zeros(3)
        for it in range(iters):
            of=(off+R@c0)*gs+0j; y,w=newton(M,Zn,sn,x,D[sh],be[sh],of); w=1/(1/w+vv); Bn=np.c_[XX*x[:,None],R*gs[:,None]][r]; dn=np.linalg.solve((Bn*w[r][:,None]).T@Bn+1e-6*np.eye(NS+3),(Bn*w[r][:,None]).T@y[r]); st=1. if it else .7; D*=1+np.clip(dn[:NS],-.3,.3)*st; c0+=st*dn[NS:]
            if it in (0,2,iters-1): of=(off+R@c0)*gs; gd=np.exp(np.linspace(-1.6,1.6,9)*(1 if it<4 else .35)); lv=np.array([np.bincount(sh[r],loglik(M,Zn,sn,x,None,D[sh],np.maximum(be*f,1e-6)[sh]+D[sh]**2*vv,of,0*of,r,True),NS) for f in gd]); be=np.maximum(be*gd[lv.argmax(0)],1e-6)
        lp[e]=loglik(M,Zn,sn,x,np.sqrt(np.maximum(vv,1e-12)),D[sh],be[sh],of,0*of,e); bes.append(be.copy())
    return np.array([np.nanmean(lp[sh==s]) for s in range(NS)]),np.mean(bes,0)
def slopes(M,G,n,R,parts):
    """size of the predicted changes in the unseen data: 1 means predicted in full; one fit over all shells and one per shell"""
    sh=M["shell"]; ob=M["obs"][:,n]; gs=G.gsc; XX=lam_xx(M); D=np.ones(NS); be=np.full(NS,.01); c0=np.zeros(3); P=np.array(parts).T*gs[:,None]; b=np.ones(P.shape[1])
    for it in range(6): of=(R@c0)*gs+P@b; y,w=newton(M,M["Zo"][:,n],M["sZ"][:,n],G.z,D[sh],be[sh],of+0j); w=np.where(ob,1/(1/w+G.cov[:,0,0]),0); Bn=np.c_[XX*G.z[:,None],R*gs[:,None],P]; H=(Bn*w[:,None]).T@Bn+1e-9*np.eye(Bn.shape[1]); d=np.linalg.solve(H,(Bn*w[:,None]).T@y); D*=1+np.clip(d[:NS],-.3,.3); c0+=d[NS:NS+3]; b=b+d[NS+3:]; r2=np.array([(w*y**2)[(sh==s)].sum()/ob[sh==s].sum() for s in range(NS)]); be=np.clip(be*np.clip(r2,.5,2),1e-6,1)
    return b,np.sqrt(np.diag(np.linalg.inv(H)))[NS+3:]
def run6(k):
    f=DH/("t%d.pkl"%k)
    if f.exists(): return
    try:
        t0=time.time(); P,Rn=folds()[k]; F=P["F"]; lab=P["lab"]; te=P["te"]; tr=P["tr"]; ML=prep(); ML["U"]=ML["U"]*0; labs,J=setup(0); J={n:J[n] for n in te}; mw.bf.LW=None; M=high(); ks=[dict(np.load(DH/("K%02d.npz"%n))) for n in range(N)]; res={}
        # numbers of the left-out crystals from reflections to 2.5 A
        for n in te:
            Jn=J[n]; W=Jn[:,F.wi]; Bc=Jn[:,F.bi]; fx=Jn[:,F.fx]; W3=[W@v.astype(np.float32) for v in (F.V[0],Rn[0])]; B3=[Bc@v.astype(np.float32) for v in (F.V[1],Rn[1])]; vf=np.where(F.isr,.1**2,0.); vf[~F.isr]=F.vs; C={}
            def go(use,rw=0,rb=0,G=F.snap,K=0):
                X=np.concatenate([fx[:,:24],W3[rw],fx[:,24:25],B3[rb]],1); v=np.r_[vf[:24],np.ones(3),vf[24],np.ones(3)]*use
                e,Cs=coef(ML,G,n,X,np.diag(v),K,np.zeros(len(X),complex)); c=np.zeros(31); c[v>0]=Cs[0][0]; return c,Cs[0][1],Cs[0][2],Cs[0][3]
            isr=np.r_[F.isr[:24],np.zeros(7,bool)]; i=np.arange(31); u={"scale and B":i<0,"rigid":isr,"stretch":i<24,"warp":i<27,"molecule B":i<28,"B field":i<31}
            for a,b in u.items(): C[a]=go(b*1.)
            C["random warp"]=go((i<27)*1.,rw=1); C["random B field"]=go((i<31)*1.,rb=1); C["density"]=go((i<31)*1.,G=F,K=3); C["no density, last fit"]=go((i<31)*1.,G=F); res[n]=dict(C=C)
        print("fold",k,"numbers from 2.5 A %.0fs"%(time.time()-t0),flush=True); del J,ML
        c_tr=np.c_[F.c[:,F.fx[:24]],np.array([F.al[j] for j in range(len(tr))]),F.c[:,F.fx[24:25]],F.be]; offs=[sum(pred(ks[m],c_tr[j],k,F,0)) for j,m in enumerate(tr)]; G0=train(M,ks,tr,[0*o for o in offs],np.zeros((len(tr),0))); print("fold",k,"common structure %.0fs"%(time.time()-t0),flush=True); G1=train(M,ks,tr,offs,F.A); GP=[]
        for s in range(2): Ap=F.A[np.random.default_rng(s).permutation(len(tr))]; th,cov,bt,lam=emA(G1.X,G1.Ms,G1.ob,np.where(M["cen"],1.,.5),M["shell"],G1.bt.copy(),Ap,G1.lam.copy()); GP.append(Box(z=th[:,0],T=th[:,1:],cov=cov,gsc=G1.gsc))
        print("fold",k,"components %.0fs"%(time.time()-t0),"variance",G1.lam.mean(0).tolist(),flush=True)
        for n in te:
            R=nuis(M,ks[n]); q=res[n]; C=q["C"]; E={}
            for a in LAY: x,y=pred(ks[n],C[a][0],k,F,0,(a=="random warp",a=="random B field")); E[a]=test(M,G0,n,R,x+y)
            x,y=pred(ks[n],C["density"][0],k,F,0); E["density"]=test(M,G1,n,R,x+y,C["density"][1]); x2,y2=pred(ks[n],C["no density, last fit"][0],k,F,0); E["no density, last fit"]=test(M,G1b(G1),n,R,x2+y2)
            for s in (0,1): E["density shuffled %d"%s]=test(M,GP[s],n,R,x+y,C["density"][1])
            c=C["B field"][0]; r=np.zeros(31); r[:24]=c[:24]; w=np.zeros(31); w[24:27]=c[24:27]; ri=pred(ks[n],r,k,F,0)[0]; wa=pred(ks[n],w,k,F,0)[0]; bb=pred(ks[n],c,k,F,0)[1]; q["slope"]=slopes(M,G0,n,R,[ri,wa,bb]); q["E"]=E; print(IDS[n],"%.0fs"%(time.time()-t0),{a:round(float(v[0].mean()-E["scale and B"][0].mean()),4) for a,v in E.items()},"slopes",np.round(q["slope"],2).tolist(),flush=True)
        pickle.dump(dict(res=res,te=te,tr=tr,lam=G1.lam,z=G0.z,T=G1.T,g=G0.gsc),open(f,"wb"))
    except Exception: import traceback; print("FAILED",k,traceback.format_exc()[-1800:],flush=True)
def G1b(G): return Box(z=G.z,T=G.T,cov=G.cov,gsc=G.gsc)
if __name__=="__main__":
    from multiprocessing import get_context
    t0=time.time(); U,S=basis(); print("columns",U.shape,S.shape,flush=True)
    if len(sys.argv)>1: cols(0); print("one crystal %.0fs"%(time.time()-t0)); sys.exit()
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(cols,range(N),chunksize=1): pass
        print("columns done %.0fs"%(time.time()-t0),flush=True)
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(run6,range(6),chunksize=1): pass
    print("DONE %.0fs"%(time.time()-t0))
