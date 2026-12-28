import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ilocal import *
import warnings; warnings.filterwarnings("ignore")
def dev(M,R,U,Z,fr,m,k_):   # crystal m seen from the mean of fit fr (K=0): deviation y and weight w
    sh=M["shell"]; off=(U[:,m]+R@fr["c"][k_])*fr["gsc"]; ce=L.Cells(np.arange(len(sh)),np.zeros(len(sh),int),Z[:,m],np.maximum(M["sZ"][:,m],1e-6),M["cen"],sh,np.array([0]),np.arange(len(sh)),np.array([0]),1,1); _,g,h=L.cell_loglik(fr["z"],(fr["D"][sh,k_],fr["beta"][sh,k_],off.real,off.imag),ce,derivs=2); w=np.maximum(-h,1e-3); return np.clip(g/w,-3,3),1/(1/w+fr["cov"][:,0,0])
def proj(Xl,Nu,y,w,extra=None):    # weighted removal; returns cleaned y (and cleaned extra columns)
    A_=np.c_[Nu,Xl]; sw=np.sqrt(w)[:,None]; Aw=A_*sw; G=np.linalg.cholesky(Aw.T@Aw+1e-5*np.eye(A_.shape[1])*np.trace(Aw.T@Aw)/A_.shape[1]); sol=lambda t:np.linalg.solve(G.T,np.linalg.solve(G,Aw.T@(t*sw))); o=y-A_@sol(y[:,None])[:,0]; return o if extra is None else (o,extra-A_@sol(extra))
def ppca(Y,V,K,it=40):
    N,P=Y.shape; W_=1/V; mu=np.zeros(P); r=Y; U_,S,Vt=np.linalg.svd(r*np.sqrt(np.median(W_)),full_matrices=False); a=U_[:,:K]*np.sqrt(N); t=Vt[:K].T*S[:K]/np.sqrt(N)/np.sqrt(np.median(W_)); lam=(t**2).mean(0)+1e-8
    for _ in range(it):
        mu=((Y-a@t.T)*W_).sum(0)/W_.sum(0); r=Y-mu; C=np.array([np.linalg.inv((t*W_[n][:,None]).T@t+np.eye(K)) for n in range(N)]); a=np.array([C[n]@(t.T@(W_[n]*r[n])) for n in range(N)]); a-=a.mean(0); Aa=C+np.einsum("ni,nj->nij",a,a); G=np.einsum("np,nij->pij",W_,Aa)+np.diag(1/lam); t=np.linalg.solve(G,np.einsum("np,ni->pi",W_*r,a)[...,None])[...,0]; lam=(t**2).mean(0)+np.einsum("pii->i",np.linalg.inv(G))/P+1e-9
    return mu,t,a
def analyse(lab,local,Kmax=2,seed=0):
    M=prep(); R,U=nuis(M); Xl,tl=(frame_design if local==2 else local_design)(M); Xs,ts=ring_design(M); sh=M["shell"]; ec=M["ec"]; s2=1/M["dref"]**2; Z=M["Zo"] if lab=="fr" else pickle.load(open(OUT/(lab+"_Z.pkl"),"rb"))["Z"]; half=np.random.default_rng(8).random(len(ec))<.5; full=tuple(range(6)); rs=sorted({t[0] for t in ts}); ix={r:[i for i,t in enumerate(ts) if t[0]==r] for r in rs}; out=[]
    for n in full:
        print(n,Xl.shape,flush=True) if n==0 else None; tr=tuple(x for x in full if x!=n); fr=pickle.load(open(OUT/"fr"/("%s_%s_K0.pkl"%(lab,"".join(map(str,tr)))),"rb")); z=fr["z"]; Nu=np.zeros((len(z),10)); Nu[np.arange(len(z)),sh]=z; Nu=np.c_[Nu,np.ones(len(z)),R.real]; Xo=Xl if local else np.zeros((len(z),0))
        Y=[];V=[]
        for k_,m in enumerate(tr): y,w=dev(M,R,U,Z,fr,m,k_); Y.append(proj(Xo,Nu,y,w)); V.append(1/w)
        Y=np.array(Y); V=np.array(V); o=fr["lo"][n]; parts=[]
        for (fit,ev),q in zip(((half,~half),(~half,half)),o):
            yf=proj(Xo[fit],Nu[fit],q["y"][fit],q["w"][fit]); ye,Xe=proj(Xo[ev],Nu[ev],q["y"][ev],q["w"][ev],Xs[ev]); parts.append((fit,ev,yf,q["w"][fit],ye,q["w"][ev],Xe))
        res={}
        for K in range(1,Kmax+1):
            mu,t,a=ppca(Y,V,K); g=[]; num=np.zeros(len(rs)); den=np.zeros(len(rs)); A_=[]; sz=np.zeros(len(rs)); nu0=np.zeros((20,len(rs))); de0=np.zeros((20,len(rs))); rng=np.random.default_rng(seed)
            for fit,ev,yf,wf,ye,we,Xe in parts:
                r=yf-mu[fit]; T_=t[fit]; ah=np.linalg.solve((T_*wf[:,None]).T@T_+np.eye(K),T_.T@(wf*r)); A_.append(ah); e0=ye-mu[ev]; p=t[ev]@ah; g.append(1-(we*(e0-p)**2).sum()/(we*e0**2).sum())
                sw=np.sqrt(we); 
                for j,r_ in enumerate(rs):
                    i=ix[r_]; B=Xe[:,i]*sw[:,None]; G=B.T@B+1e-3*np.eye(len(i))*np.trace(B.T@B)/len(i); bo=np.linalg.solve(G,B.T@(e0*sw)); bt=np.linalg.solve(G,B.T@(t[ev]*sw[:,None])); bp=bt@ah; v=(we*(e0-p)**2).mean(); num[j]+=bp@G@bo/v; den[j]+=bp@G@bp/v; sz[j]+=(e0*e0*we).sum()*0+np.linalg.norm(bo)
                    for c in range(20):
                        if j==0 and c==0: rd=[ (lambda x:x/np.linalg.norm(x)*np.linalg.norm(ah))(rng.normal(size=K)) for _ in range(20)]
                        b0=bt@rd[c]; nu0[c,j]+=b0@G@bo/v; de0[c,j]+=b0@G@b0/v
            res[K]=dict(gain=np.mean(g),num=num,den=den,a=A_,t=t.astype(np.float32),A=a,mu=mu.astype(np.float32),nu0=nu0,de0=de0)
        out.append(res); print(lab,"local" if local else "global",WT6[n],{K:(round(100*res[K]["gain"],2),np.round(res[K]["a"],2).tolist()) for K in res},flush=True)
    pickle.dump((rs,out),open(OUT/("local_%s_%d.pkl"%(lab,local)),"wb"))
if __name__=="__main__": analyse(sys.argv[1],int(sys.argv[2])); print("DONE")
