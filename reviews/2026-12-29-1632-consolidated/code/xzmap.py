"""Where in space does one crystal's difference map stand out from the natives?

Per voxel: the mean and standard deviation across the 34 DMSO crystals, then
z = (crystal - mean)/sd for the crystal of interest.  Natives are scored leave-one-out,
so a native is not judged against a spread it helped define.

Maps are the Stein coefficients against the ATOMIC model.  Note: the Stein correction
divides by a resolution-dependent response, which lifts the noisy high-resolution shells;
for locating a feature that is a weighting choice, not a bias, but a Tweedie map would
downweight those shells.
"""
import os,sys; sys.path.insert(0,".")
os.environ.setdefault("KW","4")
import mix
from mix import *
import numpy as np, gemmi, pickle, time
from scipy.spatial import cKDTree
from scipy.ndimage import maximum_filter

TARGETS=["UCSF-P0577","UCSF-P0075","UCSF-P1908"]   # the standout, the loudest native, a quiet ligand

if __name__=="__main__":
    t0=time.time()
    R=pickle.load(open(OUT/"lig"/"ligmaps.pkl","rb"))
    X=R["X"]; GRP=R["grp"]; ids=list(R["ids"])
    M=mix.prepmix(); H=M["hkl"].astype(np.int32); ph=M["phase"]
    amp=np.sqrt(M["eps"]*M["Sig"]); NR=len(H)
    FR=np.array(CELL.frac.mat.tolist()); ORT=np.array(CELL.orth.mat.tolist())
    mk=lambda v: np.array(gemmi.ComplexAsuData(CELL,SG,H,(v*amp*ph).astype(np.complex64))
                          .transform_f_phi_to_map(sample_rate=3.),copy=True)
    nat=np.where(GRP=="native")[0]
    g0=mk(X[:,nat[0]]); SH=np.array(g0.shape); print("grid",SH.tolist(),flush=True)
    Mn=np.stack([mk(X[:,n]) for n in nat])          # 34 maps
    mu=Mn.mean(0); sd=Mn.std(0,ddof=1)
    sd=np.maximum(sd,np.percentile(sd,1))           # floor, so empty voxels cannot blow up
    print("native maps stacked, %.0fs"%(time.time()-t0),flush=True)
    # model, with symmetry copies, protein and waters apart
    AL=list(AT)+list(WAT); XALL=np.array([a[4] for a in AL]); nprot=len(AT)
    fx=(FR@XALL.T).T; P=[];I=[]
    for g in GO:
        q=((np.array(g.rot)/24@fx.T).T+np.array(g.tran)/24)%1.
        for s in np.ndindex(3,3,3):
            w=q+np.array(s)-1; k=((w>-.1)&(w<1.1)).all(1); P.append(w[k]@ORT.T); I.append(np.where(k)[0])
    P=np.concatenate(P); I=np.concatenate(I)
    kd=cKDTree(P); kp=cKDTree(P[I<nprot]); kw=cKDTree(P[I>=nprot])
    Ip=I[I<nprot]; Iw=I[I>=nprot]
    lab=lambda i:"%s%d %s"%(AL[i][0],AL[i][1],AL[i][2])
    def peaks(m,lim,top=12):
        a=np.abs(m); pk=np.argwhere((a==maximum_filter(a,5,mode="wrap"))&(a>lim))
        if not len(pk): return []
        v=m[tuple(pk.T)]; o=np.argsort(-np.abs(v)); out=[];done=[]
        for t in o:
            f_=pk[t]/SH
            im=np.array([(np.array(q.rot)/24)@f_+np.array(q.tran)/24 for q in GO])
            if any((np.linalg.norm(((im-h_+.5)%1-.5)@ORT.T,axis=1)<1.2).any() for h_ in done): continue
            done.append(f_); x=f_@ORT.T
            dp,ip=kp.query(x); dw,iw=kw.query(x)
            kind=("water" if dw<1.0 and dw<dp else "on protein" if dp<1.2
                  else "beside protein" if dp<2.3 else "empty")
            out.append((float(v[t]),kind,float(dp),lab(Ip[ip]),float(dw)))
            if len(out)>=top: break
        return out
    print("\nnative |z| reference: the spread a native itself reaches",flush=True)
    zmax=[]
    for j,n in enumerate(nat):
        keep=np.array([k for k in range(len(nat)) if k!=j])
        mu_o=Mn[keep].mean(0); sd_o=np.maximum(Mn[keep].std(0,ddof=1),np.percentile(sd,1))
        zmax.append(float(np.abs((Mn[j]-mu_o)/sd_o).max()))
    zmax=np.array(zmax)
    print("  max |z| over the 34 natives: median %.2f, 95th %.2f, max %.2f (%s)"
          %(np.median(zmax),np.percentile(zmax,95),zmax.max(),ids[nat[int(zmax.argmax())]]),flush=True)
    for tg in TARGETS:
        n=ids.index(tg); m=mk(X[:,n])
        if GRP[n]=="native":
            j=list(nat).index(n); keep=np.array([k for k in range(len(nat)) if k!=j])
            mu_,sd_=Mn[keep].mean(0),np.maximum(Mn[keep].std(0,ddof=1),np.percentile(sd,1))
        else: mu_,sd_=mu,sd
        z=(m-mu_)/sd_
        print("\n=== %s (%s) ==="%(tg,GRP[n]),flush=True)
        print("  map sd %.4g | max |z| %.2f | voxels |z|>4: %d, >5: %d"
              %(m.std(),np.abs(z).max(),int((np.abs(z)>4).sum()),int((np.abs(z)>5).sum())),flush=True)
        print("  strongest by EXCEEDANCE (z against the natives):",flush=True)
        for v,k,dp,at,dw in peaks(z,4.0,10):
            print("     %+6.2f z  %-15s %.1f A from %-12s water %.1f"%(v,k,dp,at,dw),flush=True)
        print("  strongest by AMPLITUDE (the map itself, in its own sd):",flush=True)
        for v,k,dp,at,dw in peaks(m/m.std(),4.0,8):
            print("     %+6.2f sd %-15s %.1f A from %-12s water %.1f"%(v,k,dp,at,dw),flush=True)
    print("\nDONE %.0fs"%(time.time()-t0),flush=True)
