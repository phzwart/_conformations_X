"""Resemblance between crystals once movement is out: the deviation of each training crystal from the common structure (shrunk by its measurement error) is offered as a component to the left-out crystal. Full intensity likelihood throughout.
Then the fitted combination is cut in real space by distance to the protein, against the same cuts for the molecule placed at random."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ireml import *
from scipy.spatial import cKDTree
full=tuple(range(6)); DD=OUT/"resem"; DD.mkdir(exist_ok=True)
def one(n):
    f=DD/("r%d.pkl"%n)
    if f.exists(): return
    try:
        t0=time.time(); M=prep(); R,U=nuis(M); FS=np.asarray(shifts(M)); Z=M["Zo"]; sh=M["shell"]; tr=tuple(x for x in full if x!=n); half=np.random.default_rng(8).random(len(sh))<.5; kap=np.where(M["cen"],1.,.5); F,W,P,R1=fit(M,R,U,FS,Z,tr,0); RP=np.c_[R1,FS@P.T]; gs=F.gsc; T=[];V=[]
        for k,m in enumerate(tr):
            off=(U[:,m]+R1@F.c[k]+FS@W[k])*gs; y,w=newton(M,Z[:,m],M["sZ"][:,m],F.z,F.D[sh,k],F.beta[sh,k],off); b=kap*np.exp(F.lb[sh,k]); me=np.maximum(1/w-b,1e-6); T.append(b/(b+me)*y); V.append(b*me/(b+me))
        T=np.array(T).T; V=np.array(V).T; e={}; par={}
        def sc(name,Tk,Vk):
            K=Tk.shape[1]; G=type("S",(),{})(); G.gsc=gs; th=np.c_[F.z,Tk]; G.theta=lambda:th; c=np.zeros((len(sh),1+K,1+K)); c[:,0,0]=F.cov[:,0,0]
            for q in range(K): c[:,1+q,1+q]=Vk[:,q]
            G.cov=c; v=[score(G,Z[:,n],M["sZ"][:,n],M["obs"][:,n],M,RP,U[:,n],x,y,K) for x,y in((half,~half),(~half,half))]; e[name]=float(np.mean([q[0] for q in v])); par[name]=[q[1] for q in v]; return np.mean([q[1] for q in v],0)
        sc("modes",np.zeros((len(sh),0)),np.zeros((len(sh),0))); a=sc("five",T,V)
        for k,m in enumerate(tr): pass
        t=T@a; vt=V@(a**2)
        H=M["hkl"].astype(np.int32); amp=np.sqrt(M["eps"]*M["Sig"]); ph=M["phase"]; cell=gemmi.UnitCell(*dat["3K0N"]["cell"]); sg=gemmi.SpaceGroup("P 21 21 21"); FR=np.array(cell.frac.mat.tolist()); ORT=np.array(cell.orth.mat.tolist())
        rho=np.array(gemmi.ComplexAsuData(cell,sg,H,((t/gs)*amp*ph).astype(np.complex64)).transform_f_phi_to_map(sample_rate=3.0),copy=True); SH=rho.shape; XA=np.array([q[4] for q in A0])
        def back(r): g=gemmi.transform_map_to_f_phi(gemmi.FloatGrid(np.ascontiguousarray(r.astype(np.float32)),cell,sg)); return np.real(np.asarray(g.get_value_by_hkl(H))*np.conj(ph))/amp*gs
        def dist(X):
            fx=(FR@X.T).T; Q=[]
            for g in GO:
                q=((np.array(g.rot)/24@fx.T).T+np.array(g.tran)/24)%1.
                for s in np.ndindex(3,3,3): w=q+np.array(s)-1; k=((w>-.13)&(w<1.13)).all(1); Q.append(w[k]@ORT.T)
            G=np.stack(np.meshgrid(*[np.arange(m)/m for m in SH],indexing="ij"),-1).reshape(-1,3)@ORT.T; return cKDTree(np.concatenate(Q)).query(G)[0].reshape(SH)
        d=dist(XA); rg=np.random.default_rng(70+n); q=np.linalg.qr(rg.normal(size=(3,3)))[0]; q*=np.sign(np.linalg.det(q)); dr=dist((XA-XA.mean(0))@q.T+ORT@rg.random(3)); vol={}; z0=np.zeros((len(sh),1)); sc("whole",t[:,None],z0)
        for lab,D_ in(("",d),("random ",dr)):
            for k,m in(("protein",D_<1.6),("near",(D_>=1.6)&(D_<3.5)),("beyond",D_>=3.5)): sc(lab+k,back(rho*m)[:,None],z0); vol[lab+k]=float(m.mean())
        pickle.dump(dict(e=e,par=par,vol=vol,tr=tr,a=a,t=t,gsc=gs),open(f,"wb")); print(WT6[n],"%.0fs"%(time.time()-t0),"weights",dict(zip([WT6[i] for i in tr],a.round(2).tolist())),{k:round(v-e["modes"],4) for k,v in e.items()},"modes %.4f"%e["modes"],flush=True)
    except Exception: import traceback; print("FAILED",n,traceback.format_exc()[-900:],flush=True)
if __name__=="__main__":
    from multiprocessing import get_context
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(one,(0,1,5,4,2,3),chunksize=1): pass
    r={n:pickle.load(open(DD/("r%d.pkl"%n),"rb")) for n in full}
    for k in("five","whole","protein","near","beyond","random protein","random near","random beyond"): x=np.array([r[n]["e"][k]-r[n]["e"]["modes"] for n in full]); print(k,x.round(4).tolist(),"mean %.4f"%x.mean(),int((x>0).sum()),"volume %.2f"%np.mean([r[n]["vol"].get(k,1) for n in full]))
