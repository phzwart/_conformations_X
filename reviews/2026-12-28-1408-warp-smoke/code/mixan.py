"""Does ligand presence move the shared displacement model?
The 34 natives were all collected on one day, so native against ligand is confounded with collection batch. The clean contrast is inside the later batches: the 8 crystals with a modelled ligand against the 20 soaked crystals PanDDA called empty, which carry compound but no detected ligand.
Hotelling T-squared on the three warp numbers, the three B numbers and the three density numbers, with the label permuted inside those 28 crystals; and again with cell axis c regressed out first."""
import sys; sys.path.insert(0,".")
import mix; from mix import *
from scipy.stats import spearmanr
F=pickle.load(open(DX/"fit62.pkl","rb"))["F"]; cell=np.array([np.load(OUT/"stage1"/(d+".npz"))["cell"] for d in IDS_MIX]); cc=cell[:,2]; aa=cell[:,0]
BLK={"warp":F.al,"B field":F.be,"density":F.A,"rigid and stretch":F.c[:,F.fx[:24]]}
def T2(Y,k):
    """Hotelling T-squared between the two groups k and not k"""
    A=Y[k]; B=Y[~k]; d=A.mean(0)-B.mean(0); S=((len(A)-1)*np.cov(A.T,ddof=1)+(len(B)-1)*np.cov(B.T,ddof=1))/(len(A)+len(B)-2)
    S=np.atleast_2d(S); return float(len(A)*len(B)/(len(A)+len(B))*d@np.linalg.solve(S+1e-12*np.eye(len(S)),d))
def perm(Y,k,rg,n=20000):
    t=T2(Y,k); m=len(k); o=np.array([T2(Y,rg.permutation(k)) for _ in range(n)]); return t,float((o>=t).mean()+1/n),np.quantile(o,.95)
def resid(Y,x):
    X=np.c_[np.ones(len(x)),x]; return Y-X@np.linalg.lstsq(X,Y,rcond=None)[0]
rg=np.random.default_rng(11); sub=np.where((GRP=="ligand")|(GRP=="soaked"))[0]; isl=GRP[sub]=="ligand"
print("the clean contrast: 8 crystals with a modelled ligand against 20 soaked crystals PanDDA called empty")
print("  cell c: ligand %.2f to %.2f, soaked %.2f to %.2f, native %.2f to %.2f"%(cc[GRP=="ligand"].min(),cc[GRP=="ligand"].max(),cc[GRP=="soaked"].min(),cc[GRP=="soaked"].max(),cc[GRP=="native"].min(),cc[GRP=="native"].max()))
for nm,Y in BLK.items():
    Y=np.asarray(Y)[sub]; t,p,q95=perm(Y,isl,rg); Yr=resid(Y,cc[sub]); t2,p2,_=perm(Yr,isl,rg)
    print("  %-18s T2 %7.2f p %.4f (95%% of the permutations below %.2f) | with cell c taken out: T2 %7.2f p %.4f"%(nm,t,p,q95,t2,p2))
print("\nthe same contrast, each number on its own, ligand mean minus soaked mean in spreads of the 62 (cell taken out):")
for nm,Y in BLK.items():
    Y=np.asarray(Y)[sub]; Yr=resid(Y,cc[sub]); s=Yr.std(0,ddof=1); d=(Yr[isl].mean(0)-Yr[~isl].mean(0))/np.maximum(s,1e-12)
    pv=[float((np.array([abs(Yr[rg.permutation(isl),j].mean()-Yr[~rg.permutation(isl),j].mean()) for _ in range(4000)])>=abs(Yr[isl,j].mean()-Yr[~isl,j].mean())).mean()) for j in range(min(Y.shape[1],6))]
    print("  %-18s %s | p %s"%(nm,np.round(d[:6],2).tolist(),[round(x,3) for x in pv]))
print("\nnative against the rest, for reference (confounded with collection day):")
for nm,Y in BLK.items():
    Y=np.asarray(Y); t,p,_=perm(Y,GRP=="native",rg,4000); print("  %-18s T2 %7.2f p %.4f"%(nm,t,p))
print("\nwhat the numbers follow, over all 62 (rank r):")
for nm,Y in BLK.items():
    Y=np.asarray(Y); print("  %-18s with cell c %s | with cell a %s"%(nm,[round(float(spearmanr(Y[:,j],cc)[0]),2) for j in range(min(Y.shape[1],6))],[round(float(spearmanr(Y[:,j],aa)[0]),2) for j in range(min(Y.shape[1],6))]))
print("\nshare of each block's variance that cell c alone explains:")
for nm,Y in BLK.items():
    Y=np.asarray(Y); print("  %-18s %.2f"%(nm,1-((resid(Y,cc)**2).sum()/((Y-Y.mean(0))**2).sum())))
pickle.dump(dict(cc=cc,aa=aa,sub=sub,isl=isl),open(DX/"an.pkl","wb")); print("DONE")
