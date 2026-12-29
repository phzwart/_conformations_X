"""One displacement model over all 62 crystals: rigid, stretch, three warp fields, molecule B and three B fields, shared by native, ligand and soaked alike.
Density here is one global set of three components, the baseline the clusters have to beat."""
import sys; sys.path.insert(0,".")
import mix; from mix import *
if __name__=="__main__":
    t0=time.time(); M=prepmix(); M["U"]=M["U"]*0; lab,J=setup(0); print("crystals",NM,"reflections",len(M["ec"]),"columns",len(lab),"%.0fs"%(time.time()-t0),flush=True)
    F=fit4(M,J,lab,list(range(NM)),outer=12,last=4,log="mixed 62"); pickle.dump(dict(F=F,lab=lab),open(DX/"fit62.pkl","wb"),protocol=4); print("fit %.0fs"%(time.time()-t0),flush=True)
    sw=F.al.std(0); sb=F.be.std(0); sa=F.A.std(0)
    print("\nshared displacement model, mean per group in units of the spread over all 62:")
    for g in ("native","ligand","soaked"):
        k=GRP==g; print("  %-7s n=%2d | warp %s | B field %s | density %s"%(g,k.sum(),np.round(F.al[k].mean(0)/sw,2).tolist(),np.round(F.be[k].mean(0)/sb,2).tolist(),np.round(F.A[k].mean(0)/sa,2).tolist()))
    print("field sizes: warp",np.sqrt((F.V[0]**2).sum(0)).round(4).tolist(),"B",np.sqrt((F.V[1]**2).sum(0)).round(4).tolist(),"stretch sd %.4f"%np.sqrt(F.vs[:-1].mean()))
    # do the mixed warp fields span the same space as the native-only ones?
    P=pickle.load(open(DM/"k33_d0_all.pkl","rb"))["F"]; q_=lambda X:np.linalg.qr(X)[0]
    for a,j in (("warp",0),("B",1)): print("fields of the mixed series inside the 34-native ones,",a,np.linalg.svd(q_(F.V[j]).T@q_(P.V[j]),compute_uv=False).round(3).tolist())
    print("DONE %.0fs"%(time.time()-t0))
