"""Ordinary difference maps, |F| of one crystal minus the mean |F| of the native crystals with phases of the common model, before and after displacement is taken out.
Every coefficient that removes something is fitted on one half of the reflections and applied to the other half. Smooth modes come from the other five native crystals."""
import os; os.environ["OPENBLAS_NUM_THREADS"]="2"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ijoint import *
from imut import mutmat
from scipy.ndimage import maximum_filter
from scipy.spatial import cKDTree
M=prep(); R,U=nuis(M); FS=np.asarray(shifts(M)); sh=M["shell"]; H=M["hkl"].astype(int); half=np.random.default_rng(8).random(len(sh))<.5; full=tuple(range(6)); cell=gemmi.UnitCell(*dat["3K0N"]["cell"]); sg=gemmi.SpaceGroup("P 21 21 21"); amp=np.sqrt(M["eps"]*M["Sig"]); ORT=np.array(cell.orth.mat.tolist())
A=np.sqrt(np.maximum(M["Zo"],0)); XA=np.array([a[4] for a in A0]); RA=np.array([a[0] for a in A0])
def scaled(a,ref,w): return a*np.array([ (w*a*ref)[sh==s].sum()/(w*a*a)[sh==s].sum() for s in range(10)])[sh]
W=1/(.02+(M["sZ"]/np.maximum(2*A,.3))**2)
ref=A.mean(1)
for _ in range(5): S=np.array([scaled(A[:,n],ref,W[:,n]) for n in full]).T; ref=S.mean(1)
def grid(d):
    g=gemmi.ReciprocalComplexGrid if 0 else None; v=(d*amp*np.where(M["cen"],1,2)*M["phase"]).astype(np.complex64); m=gemmi.ComplexAsuData(cell,sg,H.astype(np.int32),v); return np.array(m.transform_f_phi_to_map(exact_size=[72,90,150],half_l=False),copy=True) if 0 else np.array(m.transform_f_phi_to_map(sample_rate=3.0),copy=True)
def peaks(rho,sig,cut):
    n=np.array(rho.shape); a=abs(rho); pk=np.argwhere((a==maximum_filter(a,3,mode="wrap"))&(a>cut*sig)); f=pk/n; best=np.full(len(pk),9.); res=np.zeros(len(pk),int); fr=np.array(cell.frac.mat.tolist())
    for o in GO:
        g=(np.array(o.rot)/24@f.T).T+np.array(o.tran)/24
        for i,x in enumerate(g):
            dl=x-(fr@XA.T).T; dl-=np.round(dl); r=np.linalg.norm(dl@ORT.T,axis=1); j=r.argmin()
            if r[j]<best[i]: best[i]=r[j]; res[i]=RA[j]
    h=np.array([rho[tuple(p)] for p in pk])/sig; return h,res,best
def layers(who,n):
    tr=tuple(x for x in full if x!=n); Phi=modes(pickle.load(open(path("fr",tr,"base"),"rb"))["W"],2)
    if who in WT6: m=WT6.index(who); a=A[:,m]; w=W[:,m]; r0=S[:,[x for x in full if x!=m]].mean(1); ob=np.ones(len(a),bool); u=U[:,m]
    else: Z,s,ob=mutmat(M,who); a=np.sqrt(np.maximum(Z,0)); w=np.where(ob,1/(.02+(s/np.maximum(2*a,.3))**2),0); r0=S.mean(1); u=U[:,6+MUT.index(who)]
    d=np.where(ob,scaled(a,r0,np.maximum(w,1e-9))-r0,0); g=np.sqrt((r0**2)).mean()/np.sqrt((M["ec"]**2)).mean(); out=[d]; X=np.zeros((len(d),10)); X[np.arange(len(d)),sh]=r0; own=(u.real*g)
    cols=[np.c_[X,own,R.real[:,3:]*0+R.real[:,3:],R.real[:,:3]],FS.real@STR.T,FS.real@Phi.T]; C=None
    for c in cols:
        C=c if C is None else np.c_[C,c]; p=np.zeros(len(d))
        for x,y in((half,~half),(~half,half)): sw=w[x][:,None]*C[x]; p[y]=C[y]@np.linalg.solve(C[x].T@sw+1e-7*np.eye(C.shape[1])*np.trace(C[x].T@sw)/C.shape[1],sw.T@d[x])
        out.append(np.where(ob,d-p,0))
    return out,w
names=["plain difference map","motion, B, scale out","stretch out","two smooth modes out"]; out={}; rng=np.random.default_rng(4)
for who,n in[(p,i) for i,p in enumerate(WT6)]+[(m,2) for m in MUT]:
    L_,w=layers(who,n); o=[]
    for k,d in enumerate(L_):
        rho=grid(d); sg_=rho.std(); sig0=sg_ if k==0 else sig0; h,res,b=peaks(rho,sg_,4.5); near=b<2.0
        nul=[(peaks(grid(d*rng.choice([-1,1],len(d))),sg_,4.5)) for _ in range(3)]; nn=np.mean([len(q[0]) /4 for q in nul]); nnear=np.mean([(q[2]<2).sum()/4 for q in nul]); mx=np.max([abs(q[0]).max() if len(q[0]) else 4.5 for q in nul]); od=np.argsort(-abs(h)); seen=[]; top=[]
        for i in od:
            if res[i] in seen: continue
            seen.append(res[i]); top.append((int(res[i]),round(float(h[i]),1),round(float(b[i]),1)))
            if len(top)==8: break
        o.append(dict(rms=float(np.sqrt((w*d*d).sum()/w.sum())),sig=float(sg_),n=len(h)/4,near=near.sum()/4,top=top,null=nn,nnear=nnear,mx=float(mx),h=h,res=res,b=b)); print(who,names[k],"rms amplitude change %.4f"%o[-1]["rms"],"map rms/plain %.2f"%(sg_/sig0),"peaks>4.5 %.0f, on protein %.0f"%(len(h)/4,near.sum()/4),"| random signs %.1f, %.1f, highest %.1f"%(nn,nnear,mx),"| top",top[:6],flush=True)
    out[who]=o
pickle.dump(out,open(OUT/"plainmaps.pkl","wb"))
