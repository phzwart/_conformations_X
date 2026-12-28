
import os,sys; os.environ["OPENBLAS_NUM_THREADS"]="1"; sys.path.insert(0,os.getcwd())
from ijoint import *
from scipy.spatial.transform import Rotation as Ro
M=prep(); R,U=nuis(M); H=M["hkl"]; cm=np.mean([a[4] for a in A0],0); xyz=np.array([a[4] for a in A0]); full=tuple(range(6))
o=[pickle.load(open(path("fr",tuple(x for x in full if x!=n),"base"),"rb")) for n in full]
# fitted corrections c of each crystal (mean over the five bases in which it takes part), columns: shift A, turn A at 15 A, B (5 A2), B-prop, aniso 2, strain 6
c=np.zeros((6,16)); k=np.zeros(6)
for n in full:
    tr=[x for x in full if x!=n]
    for i,m in enumerate(tr): c[m]+=o[n]["F"]["c"][i]; k[m]+=1
c/=k[:,None]
rows=[]
for m,p in enumerate(WT6):
    Rm,pc,q=dat[p]["place"]; x=(xyz-pc)@Rm+q; cell=gemmi.UnitCell(*dat[p]["cell"]); cell0=gemmi.UnitCell(*dat["3K0N"]["cell"]); F0=np.array(cell0.frac.mat.tolist()); O0=np.linalg.inv(F0); On=np.linalg.inv(np.array(cell.frac.mat.tolist()))
    best=None
    for g in GO:                                                     # same molecule in the asymmetric unit, any allowed origin
        for ox in itertools_product():
            f=(np.array(g.rot)/24@(np.linalg.inv(On)@x.T)).T+np.array(g.tran)/24+np.array(ox)/2; f=f-np.round((f-(F0@xyz.T).T).mean(0)); y=f@On.T; e=((f@O0.T-xyz)**2).sum(1).mean()
            if best is None or e<best[0]: best=(e,y)
    y=best[1]; d=y.mean(0)-cm; A=(xyz-cm).T@(y-y.mean(0)); u_,s_,v_=np.linalg.svd(A); rot=(v_.T@np.diag([1,1,np.sign(np.linalg.det(v_.T@u_.T))])@u_.T); w=Ro.from_matrix(rot).as_rotvec(); d=d+c[m,:3]; w=w+c[m,3:6]/15; rows.append((d,w))
d=np.array([r[0] for r in rows]); w=np.array([r[1] for r in rows]); d0,w0=d-d.mean(0),w-w.mean(0)
print("shift of the centre from the average crystal, A (along a,b,c); turn, degrees; angle, axis")
for m,p in enumerate(WT6): a=np.linalg.norm(w0[m]); print(p,d0[m].round(3).tolist(),"|",np.degrees(w0[m]).round(3).tolist(),"angle %.3f"%np.degrees(a),"axis",(w0[m]/a).round(2).tolist(),"slide along axis %.3f A"%(d0[m]@w0[m]/a),"axis passes the centre at %.1f A"%(np.linalg.norm(np.cross(w0[m],d0[m]))/a**2))
# one common pivot? find the point that moves least in all six
A=[];b=[]
X=lambda v:np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]])
A=np.concatenate([X(v) for v in w0]); b=-d0.ravel(); r,res,_,_=np.linalg.lstsq(A,b,rcond=None); left=np.sqrt(((A@r-b)**2).sum()/6); print("best common pivot, A from the centre",r.round(1).tolist(),"rms motion of that point %.3f A"%left,"against %.3f A for the centre"%np.sqrt((d0**2).sum()/6))
rng=np.random.default_rng(0); z=[]
for _ in range(2000): q_=rng.permutation(6); dd=d0[q_]; rr=np.linalg.lstsq(A,-dd.ravel(),rcond=None)[0]; z.append(np.sqrt(((A@rr+dd.ravel())**2).sum()/6))
print("same with shifts dealt to the wrong crystals: median %.3f, 5%% %.3f, p %.3f"%(np.median(z),np.percentile(z,5),np.mean(np.array(z)<=left)))
l=np.linalg.svd(w0)[1]**2; print("turns: share on axes",(l/l.sum()).round(2).tolist(),"first axis",np.linalg.svd(w0)[2][0].round(2).tolist()); l=np.linalg.svd(d0)[1]**2; print("shifts: share",(l/l.sum()).round(2).tolist(),np.linalg.svd(d0)[2][0].round(2).tolist())
B=[]
for m,p in enumerate(WT6):
    z_=np.load(OUT/"stage1"/(p+".npz")); g=np.trace(z_["b_cart"])/3; B.append((g+5*c[m,6],.2*c[m,7],*( np.diag(z_["b_cart"])-g)))
B=np.array(B); Bm=np.mean([a[5] for a in A0]); print("model mean B",round(Bm,1)); print("overall B difference, A2",(B[:,0]-B[:,0].mean()).round(2).tolist()); print("extra spread of B: change per unit of (B-20)",(B[:,1]-B[:,1].mean()).round(3).tolist()); print("aniso a,b,c",(B[:,2:]-B[:,2:].mean(0)).round(2).tolist())
sg=np.array([c[m,10:16] for m in range(6)]); print("fitted stretch, % aa bb cc ab ac bc",(100*sg/15).round(3).tolist())
pickle.dump(dict(d=d0,w=w0,B=B,c=c,pivot=r,cm=cm),open(OUT/"rigid.pkl","wb"))
