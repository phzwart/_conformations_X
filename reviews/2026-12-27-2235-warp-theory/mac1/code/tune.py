import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from mac import *
def one(a):
    M=prep(); N=len(IDS); perm=np.random.default_rng(0).permutation(N); te=perm[:6]; tr=[i for i in range(N) if i not in te]; FS=M["FS"]; R2=np.c_[M["R0"],M["RG"],FS@STR.T]; FR=fit(M,tr,0,move="rigid",outer=3); F=fit(M,tr,0,move=True,ker=kern(*a),outer=3,warm=FR); v=np.linalg.svd(F.W-F.W.mean(0),compute_uv=False)**2; r=[]
    for n in te[:3]: b=score(M,F,n,R2,0)[0]; r.append([score(M,F,n,np.c_[R2,FS@modes(F.W,q).T],0)[0]-b for q in (2,4,8)])
    print("tau",a[0],"rc",a[1],"rms %.4f"%np.sqrt((F.W**2).sum(1)/NR).mean(),"shares",(v/v.sum())[:6].round(2).tolist(),"Q 2,4,8",np.mean(r,0).round(4).tolist(),flush=True)
if __name__=="__main__":
    from multiprocessing import get_context
    with get_context("spawn").Pool(2) as p: p.map(one,[(.03,6),(.03,4),(.06,4),(.03,2.5)],chunksize=1)
