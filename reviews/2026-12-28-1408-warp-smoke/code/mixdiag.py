"""Is the clustering able to see a split at all? Force the membership that the question is about (the 8 ligand crystals against the other 54) and score it the same way as the grown ones.
Then: where do the shared displacement fields and the density components act in real space."""
import sys; sys.path.insert(0,".")
import mix; from mix import *
import mixclust as mc
from scipy.ndimage import maximum_filter
F=pickle.load(open(DX/"fit62.pkl","rb"))["F"]; Q=pickle.load(open(DX/"clusters.pkl","rb")); X,Ms,half=Q["X"],Q["Ms"],Q["half"]
M=prepmix(); M["U"]=M["U"]*0
one=Q["out"][0]; print("one cluster: cluster components, rms loading %s, rms component %s"%(np.round(np.sqrt((one["A"]**2).mean(0)),4).tolist(),np.round(np.sqrt((one["th"][:,1:]**2).mean(0)),5).tolist()))
print("  shared block owns columns",np.where(one["own"]<0)[0].tolist(),"cluster block",np.where(one["own"]>=0)[0].tolist())
btr=one["bt"].copy(); N=X.shape[1]
def run(name,lab2,G):
    R=np.zeros((N,G))+1e-3
    for g in range(G): R[lab2==g,g]=1.
    R/=R.sum(1,keepdims=True); own=np.r_[[-1]*mc.KS,sum([[g]*mc.KC for g in range(G)],[])]
    q=mc.fitG(M,X,Ms,F.bt,own,R,half,10,rounds=0,btr=btr)
    Tc=q["th"][:,1:]; print("%-28s held-out %.6f (one cluster %.6f) | rms of each cluster's own loading %s"%(name,q["score"],one["score"],[np.round(np.sqrt((q["A"][lab2==g][:,own==g]**2).mean()),4) for g in range(G)]))
    return q
run("ligand against the rest",(GRP!="ligand")*0+(GRP=="ligand")*1,2)
run("native, ligand, soaked",np.array({"native":0,"ligand":1,"soaked":2}[g] for g in GRP) if False else np.array([{"native":0,"ligand":1,"soaked":2}[g] for g in GRP]),3)
cc=np.array([np.load(OUT/"stage1"/(d+".npz"))["cell"][2] for d in IDS_MIX]); run("short cell against long",(cc<39.4).astype(int),2)
# a supervised direction: can anything in the density loadings separate ligand from soaked?
sub=np.where((GRP=="ligand")|(GRP=="soaked"))[0]; isl=GRP[sub]=="ligand"
print("\nwhere the shared displacement fields act (rms displacement per residue, A per unit number)")
B=lr.fields(0)[0]; t_,fx,wi,bi=bf.rows(pickle.load(open(DX/"fit62.pkl","rb"))["lab"])
ad=[("A",r) for r in (22,23,38,40,48,49,125,126,129,130,154,155,156,157)]; res=list(dict.fromkeys((a[0],a[1]) for a in AT)); ridx={r:i for i,r in enumerate(res)}
key=np.array([ridx[(a[0],a[1])] for a in AT])
for j in range(3):
    u=(B[:,wi]@F.V[0][:,j]).reshape(-1,3); d=np.linalg.norm(u,axis=1); pr=np.array([d[key==i].mean() for i in range(len(res))])
    o=np.argsort(-pr)[:8]; inad=np.mean([pr[ridx[r]] for r in ad]); print("  warp %d: size %.3f A | strongest %s | at the adenosine site %.3f against %.3f elsewhere"%(j+1,d.mean(),[(res[i][0]+str(res[i][1]),round(float(pr[i]),2)) for i in o],inad,pr.mean()))
Bb=mw.bfields(0)[0]
for j in range(3):
    b=Bb[:,bi-B.shape[1]]@F.V[1][:,j] if False else (Bb@np.zeros(Bb.shape[1]))
print("\nwhere the density components act")
sh=M["shell"]; H=M["hkl"].astype(np.int32); fs=np.sqrt(M["eps"]*M["Sig"]); ph=M["phase"]; cen=M["cen"]
gm2=lambda v:np.array(gemmi.ComplexAsuData(CELL,SG,H,(v*np.where(cen,1.,2.)*fs*ph).astype(np.complex64)).transform_f_phi_to_map(sample_rate=2.5),copy=True)
Pc,Ic,_=copies(np.array([a[4] for a in AT])); trp2=cKDTree(Pc); adx=np.array([a[4] for a in AT if (a[0],a[1]) in ad]); tad=cKDTree(copies(adx)[0])
m0=gm2(np.zeros(len(H))+1e-9); SH=m0.shape; G_=np.stack(np.meshgrid(*[np.arange(a)/a for a in SH],indexing="ij"),-1).reshape(-1,3)@ORT.T
dp=trp2.query(G_)[0].reshape(SH); da=tad.query(G_)[0].reshape(SH); free=dp>1.8; near=(da<5)&free
T=one["th"][:,1:]/F.gsc[:,None]
for j in range(T.shape[1]):
    m=gm2(T[:,j]); p=m**2/ (m**2).mean(); print("  component %d (%s): power at the adenosine site %.2f, elsewhere outside the protein %.2f, on protein atoms %.2f"%(j+1,"shared" if one["own"][j]<0 else "cluster",p[near].mean(),p[free&~near].mean(),p[dp<1.2].mean()))
print("DONE")
