"""Read-out of the test beyond 2.5 A, and how much of the difference between crystals each layer explains."""
import sys; sys.path.insert(0,".")
import hi2; from hi2 import *
from scipy.stats import spearmanr
M=high(); L=prep(); R={};lam=[];zs=[]
for k in range(6): p=pickle.load(open(DH/("t%d.pkl"%k),"rb")); R.update(p["res"]); lam.append(p["lam"]); zs.append((p["z"],p["g"]))
n=sorted(R); print("crystals",len(n)); e=lambda a,s=slice(None):np.array([R[i]["E"][a][0][s].mean() for i in n]); sd=[round(float(M["dref"][M["shell"]==s].min()),2) for s in range(NS)]
def line(a,b): d=e(a)-e(b); print("  %-26s over %-26s mean %7.4f median %7.4f improved %d/%d  smallest %.4f largest %.4f | by shell"%(a,b,d.mean(),np.median(d),(d>0).sum(),len(d),d.min(),d.max()),[round(float((e(a,s)-e(b,s)).mean()),3) for s in range(NS)])
print("shell limits",sd)
for a,b in (("rigid","scale and B"),("stretch","rigid"),("warp","stretch"),("random warp","stretch"),("warp","random warp"),("molecule B","warp"),("B field","molecule B"),("random B field","molecule B"),("B field","random B field"),("B field","scale and B"),("no density, last fit","scale and B"),("density","no density, last fit"),("density shuffled 0","no density, last fit"),("density shuffled 1","no density, last fit"),("density","scale and B")): line(a,b)
S=np.array([R[i]["slope"][0] for i in n]); E_=np.array([R[i]["slope"][1] for i in n])
for j,a in enumerate(("rigid+stretch","warp","B field with molecule term")): w=1/E_[:,j]**2; print("size in the unseen data of what was predicted,",a,"weighted mean %.2f median %.2f quartiles %.2f %.2f positive %d/%d more than 2 errors above 0 in %d"%((w*S[:,j]).sum()/w.sum(),np.median(S[:,j]),*np.quantile(S[:,j],[.25,.75]),(S[:,j]>0).sum(),len(n),(S[:,j]>2*E_[:,j]).sum()))
print("\nvariance of a crystal about the common structure (measurement error taken out); share explained")
for reg,names,get in (("20-2.5 A, numbers fitted on the same data",["scale and B","rigid","stretch","warp","molecule B","B field","no density, last fit","density"],lambda i,a:R[i]["C"][a][2]),("2.5-1.6 A, predicted",["scale and B","rigid","stretch","warp","molecule B","B field","random warp","random B field","no density, last fit","density"],lambda i,a:R[i]["E"][a][1])):
    V={a:np.array([get(i,a) for i in n]) for a in names}; print(" ",reg)
    for a in names: print("    %-22s typical difference in amplitude %.2f%% of the rms amplitude | share explained: pooled %.2f, median crystal %.2f, quartiles %.2f %.2f"%(a,100*np.sqrt(.5*np.median(V[a].mean(1))),1-V[a].sum()/V["scale and B"].sum(),*np.quantile(1-V[a].mean(1)/V["scale and B"].mean(1),[.5,.25,.75])),"by shell",[round(float(1-V[a][:,s].sum()/V["scale and B"][:,s].sum()),2) for s in range(NS)])
for nm,m in (("20-2.5",L),("2.5-1.6",M)):
    o=m["obs"]&(m["Zo"]>0); r=.5*m["sZ"]/np.sqrt(np.maximum(m["Zo"],1e-3)); print("measurement error in amplitude, median %.2f%%"%(100*np.median(r[o])),nm)
print("\natomic reference model against the common structure, R factor by shell")
for nm,m,z,g in (("20-2.5",L,*[getattr(pickle.load(open(DM/"k33_d0_all.pkl","rb"))["F"].snap,a) for a in ("z","gsc")]),("2.5-1.6",M,np.mean([x[0] for x in zs],0),np.mean([x[1] for x in zs],0))): a=np.abs(z); b=g*m["ec"]; print("  ",nm,"R %.3f"%(abs(a-b).sum()/a.sum()),"rms difference %.1f%% of rms amplitude"%(100*np.sqrt(((a-b)**2).mean()/(a**2).mean())),"r %.4f"%np.corrcoef(a,b)[0,1],[round(float(abs(a-b)[m["shell"]==s].sum()/a[m["shell"]==s].sum()),3) for s in range(NS)])
print("component variance beyond 2.5 A by shell (sum of three)",(1e6*np.mean([l.sum(1) for l in lam],0)).round(0).tolist())
