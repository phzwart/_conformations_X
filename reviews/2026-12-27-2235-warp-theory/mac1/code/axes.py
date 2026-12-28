import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from mac import *
M=prep(); o=pickle.load(open(OUT/"folds"/"fall.pkl","rb")); m=pickle.load(open(OUT/"modes.pkl","rb")); F=o["FM"]; FS=M["FS"]; sh=M["shell"]; N=34; rng=np.random.default_rng(0); W=m["W"]; f=W.reshape(N,3,NR)
sc=lambda X,q:(lambda u,s:u[:,:q])(*np.linalg.svd(X-X.mean(0),full_matrices=False)[:2]); cosn=lambda A,B:np.linalg.svd(np.linalg.qr(A-A.mean(0))[0].T@np.linalg.qr(B-B.mean(0))[0],compute_uv=False)
def test(l,X,Y,q): a,b=sc(X,q),sc(Y,q); r=cosn(a,b); z=np.array([cosn(a,b[rng.permutation(N)]) for _ in range(2000)]); print(l,"directions",q,"cosines",r.round(2).tolist(),"permuted median",np.median(z,0).round(2).tolist(),"95%",np.percentile(z,95,0).round(2).tolist(),"p first %.4f"%((z[:,0]>=r[0]).mean()),"p all %.4f"%(((z**2).sum(1)>=(r**2).sum()).mean()))
A,B=f[:,:,CH=="A"].reshape(N,-1),f[:,:,CH=="B"].reshape(N,-1)
for q in (1,2,3): test("movement of A alone against B alone",A,B,q)
# movement estimated from one half of the reflections, density from the other half
half=np.random.default_rng(11).random(len(sh))<.5; XX=np.c_[tuple((sh==s)*1. for s in range(NS))]; R2=np.c_[M["R0"],M["RG"],FS@STR.T]; gs=F.gsc; ker=kern(.03,4); Fr=np.asarray(FS.real,float); Wh=np.zeros((2,N,3*NR)); RS=np.zeros((2,len(sh),N))
for n in range(N):
    off=(M["U"][:,n]+R2@F.c[n]+FS@F.W[n])*gs; y,w=newton(M,M["Zo"][:,n],M["sZ"][:,n],np.asarray(F.z),F.D[sh,n],F.bt[sh,n]*F.D[sh,n]**2,off); w=np.where(M["obs"][:,n],1/(1/w+F.cov[:,0,0]),0); Nu=np.c_[XX*F.z[:,None],R2.real*gs[:,None]]; n0=Nu.shape[1]
    for h,s in enumerate((half,~half)):
        y2=y+(Fr@F.W[n])*gs; sw=np.sqrt(w[s])[:,None]; Bm=np.c_[Nu,Fr*gs[:,None]][s]*sw; G=Bm.T@Bm; q=Bm.T@(y2[s]*sw[:,0]); Q=np.linalg.solve(G[:n0,:n0]+1e-7*np.eye(n0)*np.trace(G[:n0,:n0])/n0,np.c_[G[:n0,n0:],q[:n0]]); Gs=G[n0:,n0:]-G[n0:,:n0]@Q[:,:-1]; qs=q[n0:]-G[n0:,:n0]@Q[:,-1]; v=(((y2[s]*sw[:,0])**2).sum()-q[:n0]@Q[:,-1])/s.sum(); x=ker@np.linalg.solve(Gs@ker/v+np.eye(3*NR),qs/v); Wh[h,n]=x
        b=np.r_[np.linalg.solve(G[:n0,:n0]+1e-7*np.eye(n0)*np.trace(G[:n0,:n0])/n0,q[:n0]-G[:n0,n0:]@x),x]; r=(y2[s]-np.c_[Nu,Fr*gs[:,None]][s]@b)*np.sqrt(w[s]); RS[h][s,n]=r
Wh=np.array([pr(x) for x in Wh]); 
for q in (2,3,4): test("movement, half 1 against half 2",Wh[0],Wh[1],q)
def dscore(R,q): R=R-R.mean(1,keepdims=True); G=R.T@R; G=G-np.diag(np.diag(G)); 
def dens(R,q):
    R=(R-R.mean(1,keepdims=True))/R.std(0); C=R.T@R/len(R); C=C-np.diag(np.diag(C)); l,v=np.linalg.eigh(C); return v[:,::-1][:,:q],l[::-1]
for h in (0,1):
    s=(half,~half)[h]; d,l=dens(RS[h][s],3); print("density from half",h+1,"leading eigenvalues",l[:6].round(2).tolist())
    for q in (2,3): r=cosn(d[:,:q],sc(Wh[1-h],q)); z=np.array([cosn(d[:,:q],sc(Wh[1-h],q)[rng.permutation(N)]) for _ in range(2000)]); print("   against movement from the other half, directions",q,"cosines",r.round(2).tolist(),"permuted 95%",np.percentile(z,95,0).round(2).tolist(),"p %.4f"%(((z**2).sum(1)>=(r**2).sum()).mean()))
    for cn,X in (("A",f[:,:,CH=="A"]),("B",f[:,:,CH=="B"])): pass
C=np.c_[m["a"],m["c"]]; 
for k in range(3):
    s=sc(np.r_[Wh].mean(0),3)[:,k]; p=np.array([abs(np.corrcoef(rng.permutation(s),m["c"])[0,1]) for _ in range(5000)]); r=np.corrcoef(s,m["c"])[0,1]; print("movement direction",k+1,"with cell length c r %.2f p %.4f"%(r,(p>=abs(r)).mean()))
