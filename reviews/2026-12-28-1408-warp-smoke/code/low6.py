"""Crystals in which PanDDA found nothing, against the frozen series of the 32: numbers, Stein maps. And the honest reference: DMSO crystals placed in a series that never saw them."""
import sys; sys.path.insert(0,".")
import low3; from low3 import *
sel=json.load(open(LO/"nohit.json")); f=LO/"nohit.pkl"; O=pickle.load(open(f,"rb")) if f.exists() else {}
if "folds" not in O:
    t0=time.time(); labs,J=setup(0); ref={}
    for k in range(6):
        P=pickle.load(open(D32/("k33_d0_%d.pkl"%k),"rb")); Fk=P["F"]; low1.vf=np.where(Fk.isr,.1**2,0.); low1.vf[~Fk.isr]=Fk.vs
        r={}
        for n in range(34):
            Jn=J[n]; X=np.concatenate([Jn[:,Fk.fx[:24]],Jn[:,Fk.wi]@Fk.V[0].astype(np.float32),Jn[:,Fk.fx[24:25]],Jn[:,Fk.bi]@Fk.V[1].astype(np.float32)],1); a=low1.fit(X,n,Fk.snap,0,31); b=low1.fit(X,n,Fk,3,31); r[n]=(a[0],b[1],a[2],b[2],low1.fit(X,n,Fk.snap,0,0)[2])
        ref[k]=(P["te"],P["tr"],r); print("split",k,"%.0fs"%(time.time()-t0),flush=True)
    low1.vf=np.where(F.isr,.1**2,0.); low1.vf[~F.isr]=F.vs; del J; O["folds"]=ref; pickle.dump(O,open(f,"wb"),protocol=4)
for d in sel:
    if d in O: continue
    for _ in range(400):
        if (LO/d/(d+"_original.mtz")).exists() and (LO/d/(d+"_dimple_refined.pdb")).exists(): break
        time.sleep(5)
    t0=time.time()
    try:
        si=reindex(d,LO/d/(d+"_original.mtz")); Xn,kh=new(d,LO); fits,R=residuals(B,34,Xn,kh); S,q=allst(fits,34,Xn,kh); z=np.load(LO/"hi"/"stage1"/(d+".npz")); O[d]=dict(fits=fits,S=S,q=q,cell=z["cell"],set=si,rms=z["place_rms"]); pickle.dump(O,open(f,"wb"),protocol=4); print(d,"ok setting",np.round(si,2),"%.0fs"%(time.time()-t0),flush=True)
    except Exception: import traceback; print("FAILED",d,traceback.format_exc()[-800:],flush=True)
print("ALL DONE")
