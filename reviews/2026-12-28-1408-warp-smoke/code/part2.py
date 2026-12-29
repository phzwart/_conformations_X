"""Is there a natural partition of the 34 crystals, or a curve that a straight expansion misses?"""
import sys; sys.path.insert(0,".")
import hi2; from hi2 import *
from scipy.cluster.hierarchy import linkage,fcluster,cophenet
from scipy.spatial.distance import pdist,squareform
from scipy.stats import spearmanr,pearsonr,rankdata
0 and print("files of one crystal",sorted(p.name for p in (DATA/IDS[0]).iterdir()))
rg=np.random.default_rng(0); F=pickle.load(open(DM/"k33_d0_all.pkl","rb"))["F"]; An=F.A; X9=np.c_[F.al,F.be,An]; nm=[i[-4:] for i in IDS]; cell=np.array([np.load(OUT/"stage1"/(i+".npz"))["cell"] for i in IDS]); num=np.array([int(x) for x in nm]); Is=[]; meta=[]
for i in IDS:
    m=gemmi.read_mtz_file(str(DATA/i/(i+"_original.mtz"))); meta.append((round(m.datasets[-1].wavelength,4),m.title,[h for h in m.history][:2])); z=np.load(OUT/"stage1"/(i+".npz")); Is.append(np.median(z["I"]/z["sI"]))
0 and print("wavelengths",sorted({x[0] for x in meta}),"titles",{x[1] for x in meta},"history of first",meta[0][2])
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

def dip2(x): x=np.sort((x-x.mean())/x.std()); return max((x[i+1]-x[i])*np.sqrt((i+1)*(len(x)-i-1))/len(x) for i in range(4,len(x)-5))
h=np.random.default_rng(5).random(len(dv))<.5
out=np.isin(np.array(nm),["0102","0113"]); kp=np.where(~out)[0]
print("distance to the centre of the others in units of their spread (Mahalanobis, 3 directions, leaving the crystal out)")
def mah(i): o=np.array([j for j in range(34) if j!=i]); X=Vm[o,:3]; e=Vm[i,:3]-X.mean(0); return np.sqrt(e@np.linalg.solve(np.cov(X.T),e))
mm=np.array([mah(i) for i in range(34)]); print("  ",[(nm[i],round(float(mm[i]),1)) for i in np.argsort(-mm)[:8]]); pr=np.array([mah(i) for i in (kp[0],)]); 
def pair(i): X=Vm[kp,:3]; e=Vm[i,:3]-X.mean(0); return np.sqrt(e@np.linalg.solve(np.cov(X.T),e))
print("   the two against the other 32",[round(float(pair(i)),1) for i in np.where(out)[0]],"| r of their two maps %.2f, and of a typical pair %.2f"%(np.corrcoef(dv[:,out].T)[0,1],np.median(np.corrcoef(dv.T)[np.triu_indices(34,1)])))
def sub(ix):
    d_=dv[:,ix]; d_=d_-d_.mean(1,keepdims=True); l_,v_=np.linalg.eigh(d_.T@d_/len(d_)); return l_[::-1],v_[:,::-1],d_
l2,v2,d2=sub(kp); X=v2[:,:3]*np.sqrt(l2[:3]); print("32 crystals: shares",(l2/l2.sum())[:6].round(3).tolist()); nk=[nm[i] for i in kp]
for j in range(3): x=X[:,j]; k4=((x-x.mean())**4).mean()/x.std()**4; g=np.array([(lambda y:((y-y.mean())**4).mean()/y.std()**4)(rg.normal(size=32)) for _ in range(20000)]); t=dip2(x); gd=np.array([dip2(rg.normal(size=32)) for _ in range(4000)]); gu=np.array([(lambda y:((y-y.mean())**4).mean()/y.std()**4)(rg.random(32)) for _ in range(20000)]); print("   direction",j+1,"kurtosis %.2f, p against one normal hump %.4f, against a flat spread %.3f | gap p %.3f"%(k4,(1+(g<=k4).sum())/20001,(1+(gu<=k4).sum())/20001,(1+(gd>=t).sum())/4001),"| r with cell c %.2f, a %.2f"%(spearmanr(x,cell[kp,2])[0],spearmanr(x,cell[kp,0])[0]))
for q in (1,2,3):
    Xq=X[:,:q]; o=[bic(Xq,k,40,10)[0] for k in (1,2,3)]; C_=np.cov(Xq.T).reshape(q,q); nl=np.array([(lambda Z:[bic(Z,k,30,6)[0] for k in (1,2,3)])(rg.multivariate_normal(np.zeros(q),C_,32)) for _ in range(300)]); print("   groups in",q,"direction(s): gain for 2 groups %.1f p %.3f, for 3 against 2 %.1f p %.3f"%(o[1]-o[0],(1+((nl[:,1]-nl[:,0])>=o[1]-o[0]).sum())/301,o[2]-o[1],(1+((nl[:,2]-nl[:,1])>=o[2]-o[1]).sum())/301))
R=bic(X[:,:2],2,60,20)[1]; g=R.argmax(1); print("   two groups",[[nk[i] for i in np.where(g==t)[0]] for t in (0,1)],"least certain",[(nk[i],round(float(R[i].max()),2)) for i in np.argsort(R.max(1))[:5]]); print("   cell c of the groups",[(round(float(cell[kp][g==t,2].mean()),3),round(float(cell[kp][g==t,2].std()),3)) for t in (0,1)],"sorted direction 1",[(nk[i],round(float(X[i,0]/X[:,0].std()),2)) for i in np.argsort(X[:,0])])
# prediction of left-out crystals among the 32: one expansion, shared directions with two centres, or an expansion for each group
def pred_(mode,k):
    er=tt=0
    for i in range(32):
        tr=np.array([j for j in range(32) if j!=i]); T=d2[:,tr]; 
        if mode=="one": M_=[(T.mean(1),T)]
        else:
            _,vt,_=None,None,None; ce=T-T.mean(1,keepdims=True); lw,vw=np.linalg.eigh(ce.T@ce); lb=bic((vw[:,::-1][:,:2]*np.sqrt(lw[::-1][:2])),2,40,8)[1].argmax(1); M_=[(T[:,lb==t].mean(1),T[:,lb==t] if mode=="own" else np.concatenate([T[:,lb==q]-T[:,lb==q].mean(1,keepdims=True) for q in (0,1)],1)) for t in (0,1) if (lb==t).sum()>k+1]
        B=[]
        for c0,Q in M_:
            Qc=Q-Q.mean(1,keepdims=True) if mode!="shared" else Q; lw,vw=np.linalg.eigh(Qc.T@Qc); B.append((c0,(Qc@vw[:,::-1][:,:k])/np.sqrt(lw[::-1][:k]) if k else np.zeros((len(T),0))))
        for a_,b_ in ((h,~h),(~h,h)):
            op=[]
            for c0,U in B: r=d2[a_,i]-c0[a_]; q=np.linalg.lstsq(U[a_],r,rcond=None)[0] if k else np.zeros(0); op.append((((r-U[a_]@q)**2).sum(),((d2[b_,i]-c0[b_]-U[b_]@q)**2).sum()))
            er+=min(op)[1]
        tt+=(d2[:,i]**2).sum()
    return round(float(1-er/tt),3)
print("left-out crystals among the 32, share of the deviation predicted, 0 to 4 numbers per crystal"); 
for m_,t in (("one","one centre, one expansion"),("shared","two centres, shared directions"),("own","two centres, each its own expansion")): print("  ",t,[pred_(m_,k) for k in range(5)])
# where the two crystals differ from the others
H=np.r_[L["hkl"],M["hkl"]].astype(np.int32)[al]; ph=cat("phase")[al]; db=np.where(cat("cen")[al],1.,2.)
gm=lambda y:np.array(gemmi.ComplexAsuData(CELL,SG,H,(y*np.sqrt(db)*ph).astype(np.complex64)).transform_f_phi_to_map(sample_rate=3.),copy=True)
from scipy.ndimage import map_coordinates,spline_filter
def at(m,x): return map_coordinates(m,(((x@FRC.T)%1)*np.array(m.shape)).T,order=1,mode="grid-wrap")
key=[a[0]+str(a[1]) for a in AT]; ru=list(dict.fromkeys(key)); ix=np.array([ru.index(k) for k in key]); XX=np.r_[X0_,XW]
def where(y,t):
    f=lambda y:(lambda m:(np.bincount(ix,at(m,X0_)**2)/np.bincount(ix),at(m,XW)))(gm(y)/1); r,wv=f(y); nl=[f(y*rg.choice([-1.,1.],len(y))) for _ in range(30)]; nr=np.array([q[0] for q in nl]); nw=np.array([q[1] for q in nl]); z=(r-nr.mean())/nr.std(0).mean(); zl=((nr-nr.mean())/nr.std(0).mean()).max(1); zw=wv/nw.std(); lw_=np.quantile(abs(nw/nw.std()).max(1),.95); lr=np.quantile(zl,.95); o=np.argsort(-z); print(t,"| residues above %.1f:"%lr,[(ru[i],round(float(z[i]),1)) for i in o if z[i]>lr][:24],"| waters above %.1f:"%lw_,[("HOH %d"%WAT[i][1],round(float(zw[i]),1)) for i in np.argsort(-abs(zw)) if abs(zw[i])>lw_][:14])
where(dv[:,out].mean(1)-dv[:,kp].mean(1),"the two against the 32"); where(d2[:,g==0].mean(1)-d2[:,g==1].mean(1),"the two groups of the 32")
np.savez(DH/"part2.npz",X=X,ids=np.array(nk),g=g)
