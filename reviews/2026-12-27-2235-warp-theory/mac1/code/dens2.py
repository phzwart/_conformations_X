import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from mac import *
from scipy.spatial import cKDTree
from scipy.ndimage import maximum_filter
M=prep(); o=pickle.load(open(OUT/"folds_frac"/"fall.pkl","rb")); o["FA3"]=pickle.load(open(OUT/"folds"/"fall.pkl","rb"))["FA3"]; m=pickle.load(open(OUT/"modes_frac.pkl","rb")); H=M["hkl"].astype(np.int32); amp=np.sqrt(M["eps"]*M["Sig"]); ph=M["phase"]; dbl=np.where(M["cen"],1.,2.); sh=M["shell"]; rng=np.random.default_rng(0); FR=np.array(CELL.frac.mat.tolist()); ORT=np.array(CELL.orth.mat.tolist())
grid=lambda v:np.array(gemmi.ComplexAsuData(CELL,SG,H,(v*dbl*amp*ph).astype(np.complex64)).transform_f_phi_to_map(sample_rate=3.0),copy=True)
AL=AT+WAT; X=np.array([a[4] for a in AL]); fx=(FR@X.T).T; P=[];I=[]
for g in GO:
    q=((np.array(g.rot)/24@fx.T).T+np.array(g.tran)/24)%1.
    for s in np.ndindex(3,3,3): w=q+np.array(s)-1; k=((w>-.1)&(w<1.1)).all(1); P.append(w[k]@ORT.T); I.append(np.where(k)[0])
P=np.concatenate(P); I=np.concatenate(I); kd=cKDTree(P); g0=grid(np.ones(len(sh))); SH=g0.shape; G=np.stack(np.meshgrid(*[np.arange(n)/n for n in SH],indexing="ij"),-1).reshape(-1,3)@ORT.T; dist,ni=kd.query(G,workers=1); near=I[ni]; nat=len(AT); isp=(near<nat); dp=dist
prot=cKDTree(P[I<nat]).query(G)[0]; R3={"protein <1.6":prot<1.6,"1.6-3.5":(prot>=1.6)&(prot<3.5),"beyond":prot>=3.5}; print("grid",SH,"volume",{k:round(float(v.mean()),2) for k,v in R3.items()})
def rotnull(seed):
    r=np.random.default_rng(seed); q=np.linalg.qr(r.normal(size=(3,3)))[0]; q*=np.sign(np.linalg.det(q)); S=r.random(3)
    # random placement of the two molecules as one body
    Y=(X[:nat]-X[:nat].mean(0))@q.T+ORT@S; f=(FR@Y.T).T; Q=[]
    for g in GO:
        z=((np.array(g.rot)/24@f.T).T+np.array(g.tran)/24)%1.
        for s in np.ndindex(3,3,3): w=z+np.array(s)-1; k=((w>-.1)&(w<1.1)).all(1); Q.append(w[k]@ORT.T)
    return cKDTree(np.concatenate(Q)).query(G)[0]
RN=[rotnull(s) for s in (1,2,3)]
def lab(j): a=AL[near[j]]; return ("%s %s%d %s"%("water" if near[j]>=nat else "protein",a[0],a[1],a[2]),round(float(dist[j]),1))
def report(name,F):
    A=np.asarray(F.A,float); T=np.asarray(F.T,float)/F.gsc[:,None]; print("==",name,"loadings against modes 1-3:",[[round(float(np.corrcoef(A[:,k],m["co"][:,j])[0,1]),2) for j in range(3)] for k in range(3)],"cell c",[round(float(np.corrcoef(A[:,k],m["c"])[0,1]),2) for k in range(3)])
    for k in range(3):
        r=grid(T[:,k]).ravel(); s=r.std(); e=(r**2); tot=e.sum(); nm=[max(abs(grid(T[:,k]*rng.choice([-1,1],len(sh))).ravel()).max()/s for _ in range(1)) for _ in range(5)]
        z=(r/s).reshape(SH); a=abs(z); pk=(a==maximum_filter(a,5,mode="wrap"))&(a>5); j=np.where(pk.ravel())[0]; j=j[np.argsort(-a.ravel()[j])]; seen=set(); L_=[]
        for q in j:
            l=lab(q); key=(l[0],round(float(z.ravel()[q]),1))
            if key in seen: continue
            seen.add(key); L_.append((round(float(z.ravel()[q]),1),)+l)
        print("component",k+1,"unique peaks over 5 sigma",len(L_),"| largest with random signs",np.round(nm,1).tolist(),"| variance density relative to cell mean",{q:round(float(e[v.ravel()].mean()/e.mean()),2) for q,v in R3.items()},"random placement",{q:round(float(np.mean([e[f(d)].mean()/e.mean() for d in RN])),2) for q,f in (("protein",lambda d:d<1.6),("near",lambda d:(d>=1.6)&(d<3.5)),("beyond",lambda d:d>=3.5))})
        print("   ",L_[:26])
report("fitted without movement",o["FA3"]); report("fitted beside movement",o["FM3"])
A=np.asarray(o["FM3"].A,float); u=lambda a:np.linalg.qr(a-a.mean(0))[0]; print("crystal space: principal cosines, components beside movement against modes 1-4",np.linalg.svd(u(A).T@u(m["co"]),compute_uv=False).round(2).tolist(),"| components without movement against modes 1-4",np.linalg.svd(u(np.asarray(o["FA3"].A,float)).T@u(m["co"]),compute_uv=False).round(2).tolist(),"| three random directions",np.median([np.linalg.svd(u(rng.normal(size=(34,3))).T@u(m["co"]),compute_uv=False) for _ in range(500)],0).round(2).tolist())
print("loadings beside movement",{IDS[i][-3:]:A[i].round(1).tolist() for i in range(34)})
