"""Can a change of density pass for movement, or movement for density? Simulated crystals carry only one of the two, sizes and errors as fitted to the real ones."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from mac import *
M=prep(); M["U"]=M["U"]*0; o=pickle.load(open(OUT/"folds_frac"/"fall.pkl","rb")); o["lamA"]=pickle.load(open(OUT/"folds"/"fall.pkl","rb"))["lamA"]; N=34; FS=M["FS"]; sh=M["shell"]; tr=list(range(N)); R2=np.c_[M["R0"],M["RG"],FS@STR.T]; ker=kern(.03,4); G=o["FM3"]; full=np.asarray(G.W,float)
def anm(cn,cut=13):
    i=np.where(CH==cn)[0]; n=len(i); X=CA[i]; d=X[None]-X[:,None]; r2=(d**2).sum(-1); k=(r2<cut**2)&(r2>0); g=np.where(k[...,None,None],d[...,:,None]*d[...,None,:]/np.maximum(r2,1e-9)[...,None,None],0); H=-g
    for j in range(n): H[j,j]=g[j].sum(0)
    return i,np.linalg.eigh(H.transpose(0,2,1,3).reshape(3*n,3*n))[1][:,6:26].T
AN={c:anm(c) for c in "AB"}
def nm(w): r=[]; 
def nmo(w): return [round(float(((AN[c][1]@(lambda t:t/np.linalg.norm(t))(w.reshape(3,NR).T[AN[c][0]].ravel()))**2).sum()),2) for c in "AB"]
def sim(kind,seed):
    rg=np.random.default_rng(seed); Z=M["Zo"].copy()
    for n in range(N):
        W=full[n] if kind=="movement" else 0*full[n]; T=np.asarray(G.T,float)@np.asarray(G.A,float)[n] if kind=="density" else 0; off=(M["U"][:,n]+R2@np.asarray(G.c[n],float)+FS@W)*G.gsc; D_=np.asarray(G.D,float)[sh,n]; b=np.asarray(G.bt,float)[sh,n]*D_**2; x=np.asarray(G.z,float)+T+off; e=np.where(M["cen"],rg.normal(size=len(sh)),(rg.normal(size=len(sh))+1j*rg.normal(size=len(sh)))/np.sqrt(2)); E=D_*np.where(M["cen"],x.real,x)+np.sqrt(b)*e; Z[:,n]=abs(E)**2+M["sZ"][:,n]*rg.normal(size=len(sh))
    return Z
cosn=lambda A,B:np.linalg.svd(np.linalg.qr(A-A.mean(0))[0].T@np.linalg.qr(B-B.mean(0))[0],compute_uv=False)
def rep(l,F,Fd):
    W=np.asarray(F.W,float); W=W-W.mean(0); u,s,v=np.linalg.svd(W,full_matrices=False); s2=s**2; f=W.reshape(N,3,NR); q=lambda X:np.linalg.svd(X-X.mean(0),full_matrices=False)[0][:,:2]; print("==",l,"| field rms per crystal %.4f A"%np.sqrt((W**2).sum(1)/NR).mean(),"shares",(s2/s2.sum())[:5].round(2).tolist(),"sizes of modes",(1000*s[:3]/np.sqrt(N*NR)).round(1).tolist(),"| A against B",cosn(q(f[:,:,CH=="A"].reshape(N,-1)),q(f[:,:,CH=="B"].reshape(N,-1))).round(2).tolist(),"| normal modes, A and B: mode 1",nmo(v[0]),"mode 2",nmo(v[1]),"| overlap of its two modes with the real pair %.2f"%(((np.linalg.qr(v[:2].T)[0].T@np.linalg.qr(np.linalg.svd(full,full_matrices=False)[2][:2].T)[0])**2).sum()/2),"| density variance beside movement",Fd.lam.sum(1).mean().round(6),flush=True); return dict(W=W,lam=Fd.lam)
if __name__=="__main__":
    r={"real":rep("real crystals",o["FM"],o["FM3"])}
    for kind in ("density","movement"):
        Z=sim(kind,5); FR=fit(M,tr,0,move="rigid",outer=2,Z=Z); FM=fit(M,tr,0,move=True,ker=ker,outer=3,warm=FR,Z=Z); F3=fit(M,tr,3,move=True,ker=ker,outer=2,warm=FM,Z=Z); FA=fit(M,tr,3,move=False,outer=3,Z=Z); r[kind]=rep("simulated, only "+kind,FM,F3); r[kind]["FA"]=FA.lam; r[kind]["A3"]=F3.A; print("   density variance without movement in the model %.6f"%FA.lam.sum(1).mean(),"real %.6f"%o["lamA"][3].sum(1).mean(),flush=True)
    pickle.dump(r,open(OUT/"leak_frac.pkl","wb")); print("DONE")
