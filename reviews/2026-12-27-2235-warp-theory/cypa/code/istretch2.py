import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from iwin import *
def go(lab="fr",seed=0):
    M,YW,Nu=score_data(lab); byr=list(dict.fromkeys(a[0] for a in A0)); nr=len(byr); ca=np.array([[a[4] for a in A0 if a[0]==r and a[2]=="CA"][0] for r in byr]); X=np.load(OUT/("win%d.npy"%seed),mmap_mode="r"); F=np.concatenate([np.array(X[:,:,i]).T*10 for i in range(3)],1).astype(float); half=np.random.default_rng(8).random(len(Nu))<.5; D2=((ca[:,None]-ca[None])**2).sum(-1); n0=Nu.shape[1]; g_={}
    for m,(y,w) in enumerate(YW):
        for hh,s in enumerate((half,~half)):
            sw=np.sqrt(w[s]); A=np.c_[Nu,F][s]*sw[:,None]; G=A.T@A; g=A.T@(y[s]*sw); N=G[:n0,:n0]+1e-6*np.eye(n0)*np.trace(G[:n0,:n0])/n0; Q=np.linalg.solve(N,np.c_[G[:n0,n0:],g[:n0]]); Gs=G[n0:,n0:]-G[n0:,:n0]@Q[:,:-1]; gs=g[n0:]-G[n0:,:n0]@Q[:,-1]; g_[m,hh]=((Gs+Gs.T)/2,gs,(((y[s]*sw)**2).sum()-g[:n0]@Q[:,-1])/s.sum())
    P=np.array([np.kron(np.eye(3)[i],(ca[:,j]-ca[:,j].mean())/15) for i in range(3) for j in range(3)]); Sd=lambda K:sl.block_diag(K,K,K)
    ev=lambda m,hh,d:(2*d@g_[m,1-hh][1]-d@g_[m,1-hh][0]@d)/g_[m,1-hh][2]/2
    def sol(m,hh,C): G,g,v=g_[m,hh]; return C@np.linalg.solve(G@C/v+np.eye(len(g)),g/v)
    Ca=P.T@P*.05**2+.05**2*np.kron(np.eye(3),np.ones((nr,nr)))
    e=np.array([sum(ev(m,hh,sol(m,hh,Ca)) for hh in(0,1)) for m in range(6)]); print("stretch only",e.round(0).tolist(),round(e.sum())); best=(None,e)
    for ell in(0,4,7,10,15,25):
        r=[]
        for tau in(.002,.004,.008,.016,.032): C=Ca+Sd(tau**2*(np.exp(-D2/2/ell**2) if ell else np.eye(nr))); x=np.array([sum(ev(m,hh,sol(m,hh,C)) for hh in(0,1)) for m in range(6)]); r.append((tau,x))
        q=max(r,key=lambda t:t[1].sum()); print("stretch + warp of length",ell,"tau",q[0],q[1].round(0).tolist(),round(q[1].sum()),"| extra over stretch",round((q[1]-e).sum()),flush=True)
        if q[1].sum()>best[1].sum(): best=((ell,q[0]),q[1])

    print("== chain",seed,"stretch",round(e.sum()),"best extra",round(best[1].sum()-e.sum()),best[0],flush=True)
    if seed: return
    ell,tau=7,.008; K=np.exp(-D2/2/ell**2); C=Ca+Sd(tau**2*K); Qb=np.linalg.qr(np.r_[P,np.kron(np.eye(3),np.ones(nr))].T)[0]; W=[np.array([sol(m,hh,C) for m in range(6)]) for hh in(0,1)]; pr=lambda x:x-(x@Qb)@Qb.T; N_=[pr(x) for x in W]; J=np.eye(6)-1/6; Cc=J@(N_[0]@N_[1].T+N_[1]@N_[0].T)@J/2; l,V=np.linalg.eigh(Cc); print("shares",(l[::-1]/l.sum()).round(2).tolist(),V[:,-1].round(2).tolist(),V[:,-2].round(2).tolist()); Lk=np.linalg.cholesky(K+1e-6*np.eye(nr))
    for k in(1,2):
        for m in range(6):
            o=[x for x in range(6) if x!=m]; D_=np.array([(N_[0][x]+N_[1][x])/2 for x in o]); mu=D_.mean(0); Vt=np.linalg.svd(D_-mu,full_matrices=False)[2][:k]; Pa=np.r_[P,np.kron(np.eye(3),np.ones(nr))]
            def fit(B):
                t=0
                for hh in(0,1):
                    f=[]
                    for Q in(Pa,np.r_[Pa,B]): G,g,v=g_[m,hh]; aa=np.linalg.solve(Q@G@Q.T/v+1e-6*np.eye(len(Q)),Q@g/v); f.append(ev(m,hh,Q.T@aa))
                    t+=f[1]-f[0]
                return t
            rg=np.random.default_rng(m); nul=[fit(pr(np.array([(Lk@rg.normal(size=(nr,3))).T.ravel() for _ in range(k)]))) for _ in range(200)]; f=fit(Vt); print("warp modes",k,WT6[m],"gain %.0f"%f,"random smooth fields mean %.0f 95%% %.0f"%(np.mean(nul),np.percentile(nul,95)),"p %.3f"%np.mean(np.array(nul)>=f),flush=True)
    S2=(J@N_[0]*(J@N_[1])).sum(0).reshape(3,nr).sum(0); pickle.dump(dict(byr=byr,S2=S2,W=N_,ca=ca),open(OUT/"warp_nonuniform.pkl","wb"))
for s in map(int,sys.argv[1:]): go("fr",s)
