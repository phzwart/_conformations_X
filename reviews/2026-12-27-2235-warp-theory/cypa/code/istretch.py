import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from iwin import *
def go(lab="fr"):
    M,YW,Nu=score_data(lab); byr=list(dict.fromkeys(a[0] for a in A0)); nr=len(byr); ca=np.array([[a[4] for a in A0 if a[0]==r and a[2]=="CA"][0] for r in byr]); X=np.load(OUT/"win0.npy",mmap_mode="r"); F=np.concatenate([np.array(X[:,:,i]).T*10 for i in range(3)],1).astype(float); half=np.random.default_rng(8).random(len(Nu))<.5; D2=((ca[:,None]-ca[None])**2).sum(-1); n0=Nu.shape[1]; g_={}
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
    cell=np.array([dat[p]["cell"][:3] for p in WT6]); obs=100*(cell/cell.mean(0)-1); print("cells",cell.tolist())
    st=[]; 
    for m in range(6):
        G=g_[m,0][0]+g_[m,1][0]; g=g_[m,0][1]+g_[m,1][1]; v=(g_[m,0][2]+g_[m,1][2])/2; Pa=np.r_[P,np.kron(np.eye(3),np.ones(nr))]; Ci=Pa@G@Pa.T/v; a=np.linalg.solve(Ci,Pa@g/v); se=np.sqrt(np.diag(np.linalg.inv(Ci))); E=a[:9].reshape(3,3)/15*100; s=se[:9].reshape(3,3)/15*100; st.append(E); print(WT6[m],"cell a,b,c %% from mean"%() if 0 else "cell % from mean",obs[m].round(2).tolist(),"fitted stretch %",np.diag(E).round(3).tolist(),"+/-",np.diag(s).round(3).tolist(),"shear",[(round(E[i,j]+E[j,i],3)) for i,j in((0,1),(0,2),(1,2))])
    st=np.array(st); print("correlation of fitted stretch with cell, a b c",[round(np.corrcoef(st[:,i,i],obs[:,i])[0,1],2) for i in range(3)],"slope",[round(np.polyfit(obs[:,i],st[:,i,i],1)[0],2) for i in range(3)])
    z=np.array([st[:,i,i] for i in range(3)]).ravel(); o=obs.T.ravel(); z=z-z.reshape(3,6).mean(1).repeat(6); print("pooled r %.2f slope %.2f"%(np.corrcoef(z,o)[0,1],z@o/(o@o)))
    pickle.dump(dict(best=best,st=st,obs=obs,e=e),open(OUT/"stretch.pkl","wb"))
    if best[0]:
        ell,tau=best[0]; C=Ca+Sd(tau**2*(np.exp(-D2/2/ell**2) if ell else np.eye(nr))); Qb=np.linalg.qr(np.r_[P,np.kron(np.eye(3),np.ones(nr))].T)[0]; W=[np.array([sol(m,hh,C) for m in range(6)]) for hh in(0,1)]; W=[x-(x@Qb)@Qb.T for x in W]; J=np.eye(6)-1/6; W=[J@x for x in W]; print("non-uniform warp, half vs half r",[round(np.corrcoef(W[0][m],W[1][m])[0,1],2) for m in range(6)],"rms A",[round(float(np.sqrt(max(0,W[0][m]@W[1][m]/nr))),4) for m in range(6)]); S2=(W[0]*W[1]).sum(0).reshape(3,nr).sum(0); o=np.argsort(-S2)[:12]; print("largest",[(byr[i],round(float(np.sqrt(S2[i]/6)),3)) for i in o])
go()
