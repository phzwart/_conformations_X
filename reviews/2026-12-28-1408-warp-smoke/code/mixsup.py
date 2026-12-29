"""With the cluster components forced to be new, does any split beat one cluster?
The memberships tested are the ones the question is about, not grown: the 8 ligand crystals against the rest, the three groups, and short cell against long."""
import sys; sys.path.insert(0,".")
import mix; from mix import *
import mixclust as mc
F=pickle.load(open(DX/"fit62.pkl","rb"))["F"]; Q=pickle.load(open(DX/"clusters.pkl","rb")); X,Ms,half=Q["X"],Q["Ms"],Q["half"]
M=prepmix(); M["U"]=M["U"]*0; N=X.shape[1]
one=mc.fitG(M,X,Ms,F.bt,np.array([-1]*mc.KS+[0]*mc.KC),np.ones((N,1)),half,10); btr=one["bt"].copy()
one=mc.fitG(M,X,Ms,F.bt,np.array([-1]*mc.KS+[0]*mc.KC),np.ones((N,1)),half,10,btr=btr)
print("one cluster, held-out %.4f | component rms %s"%(one["score"],np.round(np.sqrt((one["th"][:,1:]**2).mean(0)),5).tolist()))
cc=np.array([np.load(OUT/"stage1"/(d+".npz"))["cell"][2] for d in IDS_MIX])
def run(name,lab2):
    G=int(lab2.max())+1; R=np.zeros((N,G))+1e-3
    for g in range(G): R[lab2==g,g]=1.
    R/=R.sum(1,keepdims=True); own=np.r_[[-1]*mc.KS,sum([[g]*mc.KC for g in range(G)],[])]
    q=mc.fitG(M,X,Ms,F.bt,own,R,half,10,rounds=0,btr=btr); T=q["th"][:,1:]
    print("%-26s G=%d held-out %.4f (one cluster %.4f) | each cluster's own component rms %s | its members gain %s"%(
        name,G,q["score"],one["score"],[np.round(np.sqrt((T[:,own==g]**2).mean()),5) for g in range(G)],
        [round(float((q["Lt"][lab2==g,g]-one["Lt"][lab2==g,0]).mean()),3) for g in range(G)]))
    return q
run("ligand against the rest",(GRP=="ligand").astype(int))
run("native, ligand, soaked",np.array([{"native":0,"ligand":1,"soaked":2}[g] for g in GRP]))
run("short cell against long",(cc<39.4).astype(int))
rg=np.random.default_rng(3); sc=[]
for i in range(8):
    lab2=np.zeros(N,int); lab2[rg.choice(N,8,replace=False)]=1; sc.append(run("random 8 against the rest",lab2)["score"])
print("\nrandom splits of the same size: held-out %.4f to %.4f"%(min(sc),max(sc)))
print("DONE")
