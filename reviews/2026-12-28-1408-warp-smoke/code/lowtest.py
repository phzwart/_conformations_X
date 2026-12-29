import sys; sys.path.insert(0,".")
import low1; from low1 import *
t0=time.time(); B=base(); print("frozen series ready %.0fs"%(time.time()-t0),flush=True); Q=pickle.load(open(DA/"two.pkl","rb"))["R"]
for d in ("UCSF-P0102","UCSF-P0075"):
    j=IDS.index(d); print(d,"setting, as is and swapped",np.round(reindex(d,HERE/"data"/d/(d+"_original.mtz")),3)); Xn,kh=new(d,HERE/"data"); print("  columns against the stored ones, worst r %.5f"%min(np.corrcoef(Xn[:,i],B["P"][j][:,i])[0,1] for i in range(31)),"worst size ratio",round(float(max(abs(np.linalg.norm(Xn[:,i])/np.linalg.norm(B["P"][j][:,i])-1) for i in range(31))),4)); fits,R=residuals(B,34,Xn,kh); print("  numbers against the stored ones, largest difference %.4f"%abs(fits["movement"][0]-B["CO"][j][0]).max(),"| maps against the stored ones, r",{s:round(float(np.corrcoef(R[s],Q[s][:,j])[0,1]),4) for s in ("rigid","movement","density")},"%.0fs"%(time.time()-t0),flush=True)
print("DONE")
