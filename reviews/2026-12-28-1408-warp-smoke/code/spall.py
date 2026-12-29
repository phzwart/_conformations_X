"""The floor and the sensitivity: the same sparse per-crystal residual on every apo crystal and on the
eight low-occupancy ligand crystals.  Fit on half a crystal's reflections, judged on the other half.

lambda is set per crystal as a fraction of its own lambda_max = 2 max|A^T r|, the value above which the
solution is exactly zero, so the strength of the penalty means the same thing for every crystal."""
import sys; sys.path.insert(0,".")
from sparse import *
import pickle,time
R=pickle.load(open(LO/"apo_resid.pkl","rb"))
L=lipschitz(); fitm,tst=halves(0); AL=[.05,.1,.2,.4,.7]
print("reflections %d; grid %s"%(len(Hf),SHAPE),flush=True)
def one(r,tag):
    r=np.asarray(r,float); rf=np.where(fitm,r,0.)
    lmax=2*float(np.abs(AT(rf)).max()); b=float(np.sum(r[tst]**2)); o=[]
    for a in AL:
        rho=fista(rf,a*lmax,L,iters=80); pr=A(rho)
        ss=float(np.sum((r[tst]-pr[tst])**2))
        o.append(dict(alpha=a,lam=a*lmax,ss=ss,base=b,gain=100*(b-ss)/b,
                      nz=int((np.abs(rho)>1e-12).sum()),peak=float(np.abs(rho).max())))
    bg=max(o,key=lambda x:x["gain"])
    print("  %-12s best gain %6.2f%% at alpha %.2f  (nonzero %7d, peak %.4f, lam_max %.4g)"%(
        tag,bg["gain"],bg["alpha"],bg["nz"],bg["peak"],lmax),flush=True)
    return o
out={}
print("\nfloor: the 34 apo crystals",flush=True)
for n in range(34): out["apo%02d"%n]=one(R[n],"apo %d"%n)
print("\nsensitivity: the eight low-occupancy ligand crystals",flush=True)
DEP={"P1908":.08,"P2385":.10,"P1864":.12,"P2074":.12,"P1913":.14,"P0604":.16,"P1936":.20,"P0577":.26}
for s,dep in DEP.items():
    f=LO/("res_%s.pkl"%s[1:])
    if not f.exists(): print("  %-12s no cached residual"%s,flush=True); continue
    out[s]=one(pickle.load(open(f,"rb"))["R"]["density"],"%s (dep %.2f)"%(s,dep))
pickle.dump(out,open(LO/"sparse_all.pkl","wb"),protocol=4)
ap=np.array([max(x["gain"] for x in v) for k,v in out.items() if k.startswith("apo")])
print("\napo floor: best held-out gain  mean %.3f%%  sd %.3f  max %.3f%%  (above zero in %d of %d)"%(
    ap.mean(),ap.std(),ap.max(),int((ap>0).sum()),len(ap)),flush=True)
print("\n%-10s %-6s %8s %8s  %s"%("crystal","dep","gain","sd vs apo","verdict"))
for s,dep in sorted(DEP.items(),key=lambda t:-t[1]):
    if s not in out: continue
    g=max(x["gain"] for x in out[s]); z=(g-ap.mean())/(ap.std()+1e-12)
    print("%-10s %-6.2f %7.2f%% %8.1f   %s"%(s,dep,g,z,"clears the apo floor" if z>3 else "inside the apo spread"))
