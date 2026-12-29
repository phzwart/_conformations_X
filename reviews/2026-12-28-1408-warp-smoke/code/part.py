"""Is there a natural partition of the 34 crystals, or a curve that a straight expansion misses?"""
import sys; sys.path.insert(0,".")
import hi2; from hi2 import *
from scipy.cluster.hierarchy import linkage,fcluster,cophenet
from scipy.spatial.distance import pdist,squareform
from scipy.stats import spearmanr,pearsonr,rankdata
print("files of one crystal",sorted(p.name for p in (DATA/IDS[0]).iterdir()))
rg=np.random.default_rng(0); F=pickle.load(open(DM/"k33_d0_all.pkl","rb"))["F"]; An=F.A; X9=np.c_[F.al,F.be,An]; nm=[i[-4:] for i in IDS]; cell=np.array([np.load(OUT/"stage1"/(i+".npz"))["cell"] for i in IDS]); num=np.array([int(x) for x in nm]); Is=[]; meta=[]
for i in IDS:
    m=gemmi.read_mtz_file(str(DATA/i/(i+"_original.mtz"))); meta.append((round(m.datasets[-1].wavelength,4),m.title,[h for h in m.history][:2])); z=np.load(OUT/"stage1"/(i+".npz")); Is.append(np.median(z["I"]/z["sI"]))
print("wavelengths",sorted({x[0] for x in meta}),"titles",{x[1] for x in meta},"history of first",meta[0][2])
Is=np.array(Is); sol=np.array([[float(np.load(OUT/"stage1"/(i+".npz"))[k]) for k in ("k_sol","b_sol")] for i in IDS])
# maps themselves, no model of the coefficients: deviations of the Stein maps after scale, and the same with movement and B taken out
L=prep(); M=high(); cat=lambda k:np.concatenate([np.asarray(L[k]),np.asarray(M[k])]); tw=np.load(DH/"tw.npz"); al=cat("obs").all(1); sh=np.r_[L["shell"],M["shell"]+NS][al]; w=(np.sqrt(cat("eps")*cat("Sig"))*np.sqrt(np.where(cat("cen"),1.,2.)))[al]; S=tw["S"].astype(float)[al]; Y=S*w[:,None]; mu=Y.mean(1); ec=cat("ec")[al]*w; Z=np.array([(sh==s)*ec for s in range(2*NS)]+[(sh==s)*mu for s in range(2*NS)]).T; dv=Y-mu[:,None]; dv=dv-Z@np.linalg.lstsq(Z,dv,rcond=None)[0]; K=dv.T@dv/len(dv); l,v=np.linalg.eigh(K); l,v=l[::-1],v[:,::-1]; Vm=v[:,:6]*np.sqrt(l[:6]); print("shared directions of the maps, share of the deviation",(l/l.sum())[:8].round(3).tolist())
def bic(X,k,it=60,st=20):
    n,p=X.shape; best=-1e99
    for s in range(st):
        r=np.eye(k)[rg.integers(0,k,n)] if s else np.eye(k)[(np.argsort(np.argsort(X[:,0]))*k//n)]
        for _ in range(it):
            nk=r.sum(0)+1e-9; mu_=(r.T@X)/nk[:,None]; C=sum((r[:,j,None]*(X-mu_[j])).T@(X-mu_[j]) for j in range(k))/n+1e-3*np.eye(p)*X.var(); iC=np.linalg.inv(C); q=np.array([-.5*np.einsum("ni,ij,nj->n",X-mu_[j],iC,X-mu_[j])+np.log(nk[j]/n) for j in range(k)]).T-.5*np.linalg.slogdet(2*np.pi*C)[1]; mx=q.max(1,keepdims=True); ll=(mx[:,0]+np.log(np.exp(q-mx).sum(1))).sum(); r=np.exp(q-mx); r/=r.sum(1,keepdims=True)
        if ll>best: best=ll; R=r
    return best,R          # equal covariance: k groups against one
def sil(X,lab_): D_=squareform(pdist(X)); o=[]
def silh(D_,lb):
    o=[]
    for i in range(len(lb)):
        s=lb==lb[i]; s[i]=False
        if not s.any(): o.append(0); continue
        a=D_[i][s].mean(); b=min(D_[i][lb==g].mean() for g in set(lb) if g!=lb[i]); o.append((b-a)/max(a,b))
    return np.mean(o)
sets={"warp numbers":F.al,"B field numbers":F.be,"density numbers":An,"all nine":X9,"maps, 3 directions":Vm[:,:3],"maps, 2 directions":Vm[:,:2]}
res={}
for name,X in sets.items():
    X=X-X.mean(0); Dm=squareform(pdist(X)); p=X.shape[1]; u,s,_=np.linalg.svd(X,full_matrices=False); Xr=u[:,:3]*s[:3]; Cc=np.cov(Xr.T); obs=[];nul=[]
    def stats(X):
        D_=squareform(pdist(X)); Zk=linkage(X,"ward"); sl=[silh(D_,fcluster(Zk,k,"maxclust")) for k in (2,3,4)]; l1=bic(X,1,3,1)[0]; g=[bic(X,k,30,6)[0]-l1 for k in (2,3)]; sg=np.sort(D_+9e9*np.eye(len(D_)),1)[:,0]; return sl+g
    obs=stats(Xr); nul=np.array([stats(rg.multivariate_normal(np.zeros(3),Cc,34)) for _ in range(200)]) if Xr.shape[1]==3 else np.array([stats(rg.multivariate_normal(np.zeros(Xr.shape[1]),Cc,34)) for _ in range(200)]); pv=(1+(nul>=np.array(obs)).sum(0))/201; res[name]=pv
    print("%-20s silhouette for 2, 3, 4 groups %s, p %s | gain in log likelihood for 2, 3 groups %s, p %s"%(name,np.round(obs[:3],2).tolist(),pv[:3].round(3).tolist(),np.round(obs[3:],1).tolist(),pv[3:].round(3).tolist()))
print("reference for p: 34 crystals drawn from one Gaussian cloud of the same spread")
# groupings, and do independent sources give the same one
gr={k:fcluster(linkage(X-X.mean(0),"ward"),2,"maxclust") for k,X in sets.items()}
def ari(a,b):
    from math import comb
    t=np.array([[((a==i)&(b==j)).sum() for j in set(b)] for i in set(a)]); s=sum(comb(int(x),2) for x in t.ravel()); A_=sum(comb(int(x),2) for x in t.sum(1)); B=sum(comb(int(x),2) for x in t.sum(0)); e=A_*B/comb(int(t.sum()),2); return (s-e)/((A_+B)/2-e)
print("two groups from each source, agreement (1 = the same, 0 = chance)",{(a,b):round(ari(gr[a],gr[b]),2) for a,b in (("warp numbers","density numbers"),("warp numbers","maps, 3 directions"),("density numbers","maps, 3 directions"),("warp numbers","B field numbers"),("all nine","maps, 3 directions"))})
for k in ("all nine","maps, 3 directions"):
    for q in (2,3): g=fcluster(linkage(sets[k]-sets[k].mean(0),"ward"),q,"maxclust"); print(" ",k,q,"groups:",[[nm[i] for i in np.where(g==t)[0]] for t in sorted(set(g))])
# does the split of reflections give the same coordinates? noise in the picture
h=rg.random(len(dv))<.5; ca=[np.linalg.eigh(dv[a].T@dv[a])[1][:,::-1][:,:4] for a in (h,~h)]; print("map coordinates from two halves of the reflections, r",[round(abs(float(np.corrcoef(ca[0][:,j],ca[1][:,j])[0,1])),3) for j in range(4)])
# single coordinates: one hump?
def dip2(x): x=np.sort((x-x.mean())/x.std()); return max((x[i+1]-x[i])*np.sqrt((i+1)*(len(x)-i-1))/len(x) for i in range(4,len(x)-5))
for j in range(4): t=dip2(Vm[:,j]); nn=np.array([dip2(rg.normal(size=34)) for _ in range(2000)]); print("map direction",j+1,"largest gap in the middle, p %.3f"%((1+(nn>=t).sum())/2001),"| skew %.2f"%(((Vm[:,j]-Vm[:,j].mean())**3).mean()/Vm[:,j].std()**3),"| kurtosis %.2f"%(((Vm[:,j]-Vm[:,j].mean())**4).mean()/Vm[:,j].std()**4))
# what the coordinates follow
co={"order of the crystal number":num,"cell a":cell[:,0],"cell c":cell[:,2],"I over sigma":Is,"solvent amount":sol[:,0],"solvent B":sol[:,1]}
for j in range(3): print("map direction",j+1,{k:(round(float(spearmanr(Vm[:,j],x)[0]),2),round(float(spearmanr(Vm[:,j],x)[1]),3)) for k,x in co.items()})
# ---- curved or straight: is there a direction in the maps that goes with squares and products of the coordinates?
u=Vm/Vm.std(0)
def quad(Q,k,B):          # share of what a straight expansion of k terms leaves that goes with quadratic terms
    U=np.c_[np.ones(34),B[:,:k]]; R=lambda X:X-U@np.linalg.lstsq(U,X,rcond=None)[0]; q=R(Q); q=q[:,np.sqrt((q**2).sum(0))>1e-8]; q=np.linalg.qr(q)[0]; E=R(dv.T); return ((q.T@E)**2).sum()/(E**2).sum(),q.shape[1]
sc=v*np.sqrt(np.maximum(l,0)); KK=dv.T@dv
def quadK(Q,k):
    U=np.c_[np.ones(34),u[:,:k]]; Pj=np.eye(34)-U@np.linalg.pinv(U); q=np.linalg.qr(Pj@Q)[0]; E=Pj@KK@Pj; return np.trace(q.T@E@q)/np.trace(E),q.shape[1]
for k in (1,2,3):
    Q=np.array([u[:,a]*u[:,b] for a in range(k) for b in range(a,k)]).T; s,nq=quadK(Q,k); nn=np.array([quadK(Q[rg.permutation(34)],k)[0] for _ in range(4000)]); print("straight expansion with",k,"terms leaves %.2f of the deviation; quadratic terms (%d) take %.3f of that, by chance %.3f (95%% %.3f), p %.4f"%(1-(l[:k]).sum()/l.sum(),nq,s,nn.mean(),np.quantile(nn,.95),(1+(nn>=s).sum())/4001))
# leave-one-crystal-out: one centre with k straight terms, or two/three groups with their own centres
def loo(kind,k,g=1):
    er=0;tt=0
    for i in range(34):
        tr=np.array([j for j in range(34) if j!=i]); Kt=KK[np.ix_(tr,tr)]; 
        lb=fcluster(linkage(sc[tr][:,:6],"ward"),g,"maxclust") if g>1 else np.ones(33,int); best=None
        cn=[]; Uc=[]
        P=np.zeros((33,33))
        for t in set(lb): P[np.ix_(lb==t,lb==t)]=1/(lb==t).sum()
        W=np.eye(33)-P; Kw=W@Kt@W; lw,vw=np.linalg.eigh(Kw); vw=vw[:,::-1][:,:k]; lw=lw[::-1][:k]; dirs=(W@vw)/np.sqrt(lw) if k else np.zeros((33,0))   # directions as combinations of training maps
        # fit on half the reflections, error on the other: choose the group and numbers on half A
        e=[]
        for a,b in ((h,~h),(~h,h)):
            Tm=dv[:,tr]; opt=[]
            for t in set(lb):
                c0=Tm[:,lb==t].mean(1); Dd=Tm@dirs; r=dv[a,i]-c0[a]; q=np.linalg.lstsq(Dd[a],r,rcond=None)[0] if k else np.zeros(0); opt.append((((r-Dd[a]@q)**2).sum(),((dv[b,i]-c0[b]-Dd[b]@q)**2).sum()))
            e.append(min(opt)[1])
        er+=sum(e); tt+=(dv[:,i]**2).sum()
    return 1-er/tt
print("left-out crystals, share of the deviation predicted (numbers from half of the reflections, tested on the other half)")
for g in (1,2,3): print("  ",g,"centre(s) with 0 to 5 shared straight terms",[round(float(loo("",k,g)),3) for k in range(6)])
def loq(k,quad_):
    er=0;tt=0
    for i in range(34):
        tr=np.array([j for j in range(34) if j!=i]); Tm=dv[:,tr]; m_=Tm.mean(1); Tc=Tm-m_[:,None]; lw,vw=np.linalg.eigh(Tc.T@Tc); vw=vw[:,::-1][:,:k]*np.sqrt(33); 
        Bf=lambda a:np.r_[1,a,[a[p]*a[q] for p in range(k) for q in range(p,k)]] if quad_ else np.r_[1,a]
        G=np.array([Bf(a) for a in vw]); Wt=np.linalg.solve(G.T@G+1e-6*np.eye(G.shape[1]),G.T@Tm.T).T; 
        for a,b in ((h,~h),(~h,h)):
            x=np.linalg.lstsq(Wt[a][:,1:k+1],dv[a,i]-Wt[a][:,0],rcond=None)[0]
            Ga=Wt[a].T@Wt[a]; ga=Wt[a].T@dv[a,i]
            for _ in range(15):
                f_=Bf(x); J=np.array([(Bf(x+1e-4*np.eye(k)[p])-f_)/1e-4 for p in range(k)]).T; x=x+np.linalg.lstsq(J.T@Ga@J,J.T@(ga-Ga@f_),rcond=None)[0]*.7
            er+=((dv[b,i]-Wt[b]@Bf(x))**2).sum()
        tt+=(dv[:,i]**2).sum()
    return 1-er/tt
print("   one centre, straight against curved (squares and products added), 1 to 3 numbers per crystal",[(round(float(loq(k,False)),3),round(float(loq(k,True)),3)) for k in (1,2,3)])
np.savez(DH/"part.npz",Vm=Vm,l=l,ids=np.array(nm),g2=gr["maps, 3 directions"],a=cell[:,0],c=cell[:,2])
