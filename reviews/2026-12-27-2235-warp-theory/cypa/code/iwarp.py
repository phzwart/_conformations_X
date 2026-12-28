"""Global series on un-warped density. Crystal n = [mean + sum_k a_nk t_k](x - u_n(x)); u_n is a smooth field over the CA atoms (GP: size tau, length ell), first order in u.
1. choose tau, ell by predicting the other half of the reflections; 2. is the warp itself shared between crystals (cross-half 6x6 covariance, leave-one-out)?; 3. PPCA on what the warp leaves, tested on left-out crystals and on planted changes."""
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from iwin import *
def warp(lab):
    M,YW,Nu=score_data(lab); byr=list(dict.fromkeys(a[0] for a in A0)); nr=len(byr); ca=np.array([[a[4] for a in A0 if a[0]==r and a[2]=="CA"][0] for r in byr]); X=np.load(OUT/"win0.npy",mmap_mode="r"); Nr=len(Nu); F=np.concatenate([np.array(X[:,:,i]).T*10 for i in range(3)]+[np.array(X[:,:,6]).T,np.array(X[:,:,7]).T],1).astype(np.float64)  # per Angstrom; + residue B (x5 A^2)
    half=np.random.default_rng(8).random(Nr)<.5; D2=((ca[:,None]-ca[None])**2).sum(-1); n0=Nu.shape[1]; g_={}
    for m,(y,w) in enumerate(YW):
        for hh,s in enumerate((half,~half)):
            sw=np.sqrt(w[s]); A=np.c_[Nu,F][s]*sw[:,None]; G=A.T@A; g=A.T@(y[s]*sw); N=G[:n0,:n0]+1e-6*np.eye(n0)*np.trace(G[:n0,:n0])/n0; Q=np.linalg.solve(N,np.c_[G[:n0,n0:],g[:n0]]); Gs=G[n0:,n0:]-G[n0:,:n0]@Q[:,:-1]; gs=g[n0:]-G[n0:,:n0]@Q[:,-1]; yy=((y[s]*sw)**2).sum()-g[:n0]@Q[:,-1]; g_[m,hh]=((Gs+Gs.T)/2,gs,yy/s.sum(),yy)
    print(lab,"grams done",flush=True)
    def solve(m,hh,tau,ell,tb):
        G,g,v,_=g_[m,hh]; K=np.exp(-D2/2/ell**2) if ell else np.eye(nr); C=sl.block_diag(*[tau**2*K]*3,tb**2*np.eye(nr),tb**2*np.eye(nr)); return C@np.linalg.solve(G@C/v+np.eye(len(g)),g/v)
    def ev(m,hh,d): G,g,v,yy=g_[m,1-hh]; return (2*d@g-d@G@d)/v/2
    best=None; tab=[]
    for ell in(0,3,6,10,15,25,40):
        for tau in(.003,.006,.0125,.025,.05,.1):
            e=np.array([sum(ev(m,hh,solve(m,hh,tau,ell,.2)) for hh in(0,1)) for m in range(6)]); tab.append((ell,tau,e)); 
            if best is None or e.sum()>best[2].sum(): best=(ell,tau,e)
        q=max((t for t in tab if t[0]==ell),key=lambda t:t[2].sum()); print("length %d A: best tau %.4f, gain in log-likelihood on the unseen half, per crystal"%(ell,q[1]),q[2].round(0).tolist(),"sum %.0f"%q[2].sum(),flush=True)
    e0=np.array([sum(ev(m,hh,solve(m,hh,1e-6,0,.2)) for hh in(0,1)) for m in range(6)]); print("residue B alone",e0.round(0).tolist())
    ell,tau,_=best; ds=[np.array([solve(m,hh,tau,ell,.2) for m in range(6)]) for hh in(0,1)]; J=np.eye(6)-1/6; U_=[J@d[:,:3*nr] for d in ds]
    cc=np.array([[np.corrcoef(U_[0][a],U_[1][b])[0,1] for b in range(6)] for a in range(6)]); print("warp field half vs half, same crystal",np.diag(cc).round(2).tolist()); C=(U_[0]@U_[1].T+U_[1]@U_[0].T)/2; l,V=np.linalg.eigh(C); print("shared warp: eigenvalue shares",(l[::-1]/l.sum()).round(2).tolist(),"pattern 1",V[:,-1].round(2).tolist(),"pattern 2",V[:,-2].round(2).tolist()); print("rms warp per crystal A",[round(float(np.sqrt((U_[0][m]*U_[1][m]).sum()/nr)) if (U_[0][m]*U_[1][m]).sum()>0 else 0,4) for m in range(6)])
    both=[]
    for m in range(6):
        G=g_[m,0][0]+g_[m,1][0]; g=g_[m,0][1]+g_[m,1][1]; g_[m,2]=(G,g,(g_[m,0][2]+g_[m,1][2])/2,0); both.append(solve(m,2,tau,ell,.2))
    # is it only a homogeneous stretch? affine field (9 strain/turn + 3 shift), same prior freedom, on the unseen half
    Bf=np.array([np.r_[np.outer(np.r_[1.,0,0,0][:0],[]).ravel()] if 0 else np.kron(np.eye(3)[i],(np.c_[np.ones(nr),(ca-ca.mean(0))/15])[:,j]) for i in range(3) for j in range(4)]); Pz=np.c_[Bf,np.zeros((12,2*nr))]; ea=[]
    for m in range(6):
        t=0
        for hh in(0,1): G,g,v,_=g_[m,hh]; a=np.linalg.solve(Pz@G@Pz.T/v+np.eye(12)/.05**2,Pz@g/v); t+=ev(m,hh,Pz.T@a)
        ea.append(t)
    print("affine only, per crystal",np.round(ea).tolist(),"sum %.0f"%sum(ea)); Qb=np.linalg.qr(Bf.T)[0]; print("share of warp variance (cross-half) that is affine",[round(float((U_[0][m]@Qb)@(U_[1][m]@Qb)/(U_[0][m]@U_[1][m])),2) for m in range(6)])
    # leave-one-out: do warp modes from five crystals carry to the sixth?
    for k in(1,2,3):
        r=[]
        for m in range(6):
            o=[x for x in range(6) if x!=m]; mu=np.mean([both[x] for x in o],0); W=np.array([both[x]-mu for x in o]); Vt=np.linalg.svd(W,full_matrices=False)[2][:k]; t=0; t_r=[]
            def fit(P):
                s=0
                for hh in(0,1):
                    G,g,v,_=g_[m,hh]; a=np.linalg.solve(P@G@P.T/v+1e-3*np.eye(len(P))*np.trace(P@G@P.T/v),P@(g-G@mu)/v); d=mu+P.T@a; s+=ev(m,hh,d)-ev(m,hh,mu)
                return s
            rg=np.random.default_rng(m); K=np.exp(-D2/2/ell**2) if ell else np.eye(nr); Lk=np.linalg.cholesky(K+1e-6*np.eye(nr)); nul=[fit(np.array([np.r_[(Lk@rg.normal(size=(nr,3))).T.ravel(),np.zeros(2*nr)] for _ in range(k)])*.02) for _ in range(20)]; r.append((round(fit(Vt),1),round(float(np.mean(nul)),1),round(float(np.max(nul)),1)))
        print("warp modes",k,"left-out gain (found, random smooth field mean, max of 20)",r,flush=True)
    pickle.dump(dict(best=(ell,tau),tab=tab,ds=ds,both=both,byr=byr,ca=ca,C=C,V=V,l=l),open(OUT/("warp_%s.pkl"%lab),"wb"))
if __name__=="__main__":
    for l in sys.argv[1:]: warp(l)
    print("DONE")
