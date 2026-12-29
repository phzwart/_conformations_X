"""Density components of all 34 crystals from 20 to 1.6 A, movement and B removed with the fields of the all-crystal fit. No twinning. Keeps the working values, so that halves and shuffles of the crystals can be rebuilt."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import hi2; from hi2 import *
D1=HERE/"d1.6"; DA=D1/"all"; (DA/"stage1").mkdir(parents=True,exist_ok=True)
for i in IDS:
    if not (DA/"stage1"/(i+".npz")).exists(): os.symlink(D1/"stage1"/(i+".npz"),DA/"stage1"/(i+".npz"))
FA_=pickle.load(open(DM/"k33_d0_all.pkl","rb"))["F"]
def basis_all():
    B=fields(0)[0]; Bb=bfields(0)[0]; nd=B.shape[1]; F=FA_; return np.c_[B[:,F.fx[:24]],B[:,F.wi]@F.V[0].astype(np.float32)],np.c_[Bb[:,F.fx[24]-nd],Bb[:,F.bi-nd]@F.V[1].astype(np.float32)]
hi2.high=lambda:pickle.load(open(D1/"high.pkl","rb")); hi2.basis=basis_all; hi2.DH=DA
def c_(n): return hi2.cols(n)
if __name__=="__main__":
    from multiprocessing import get_context
    t0=time.time()
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(c_,range(N),chunksize=1): pass
    print("columns %.0fs"%(time.time()-t0),flush=True); F=FA_; M=hi2.high(); ks=[dict(np.load(DA/("K%02d.npz"%n))) for n in range(N)]; c=np.c_[F.c[:,F.fx[:24]],F.al,F.c[:,F.fx[24:25]],F.be]; off=[sum(pred(ks[n],c[n],0,F,0)) for n in range(N)]; G=train(M,ks,list(range(N)),off,F.A); print("beyond 2.5 A %.0fs"%(time.time()-t0),flush=True); del ks
    L=prep(); lab,J=setup(0); sh=L["shell"]; gs=F.gsc; kap=np.where(L["cen"],1.,.5); ob=L["obs"]; X=np.zeros(ob.shape); Ms=np.ones_like(X)
    for n in range(N): x=F.z+F.T@F.A[n]; b=F.bt[sh,n]*F.D[sh,n]**2; of=(L["R0"]@F.c0[n]+J[n]@F.c[n].astype(np.float32))*gs; y,w=newton(L,L["Zo"][:,n],L["sZ"][:,n],x,F.D[sh,n],b,of); X[:,n]=x+y; Ms[:,n]=np.maximum(1/w-kap*F.bt[sh,n],1e-6)
    pickle.dump(dict(A=F.A,low=dict(X=X,Ms=Ms,ob=ob,bt=F.bt,lam=F.lam,g=gs,T=F.T,sh=sh,kap=kap),high=dict(X=G.X,Ms=G.Ms,ob=G.ob,bt=G.bt,lam=G.lam,g=G.gsc,T=G.T,sh=M["shell"],kap=np.where(M["cen"],1.,.5))),open(DA/"work.pkl","wb"),protocol=4); print("DONE %.0fs"%(time.time()-t0))
