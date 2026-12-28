"""Are the shared smooth modes plausible motions of this protein? Compared with (1) elastic-network normal modes, alone and in the crystal, (2) coordinate differences of independently refined cyclophilin A crystals that are not among the six, (3) refined coordinates of the six themselves.
Reference: random smooth fields of the same correlation length with rigid motion and strain projected out, 2000 draws."""
import os; os.environ["OPENBLAS_NUM_THREADS"]="2"
import sys,glob; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ijoint import *
dc=pickle.load(open(OUT/"decomp.pkl","rb")); fr=pickle.load(open(OUT/"reml"/"fr_full.pkl","rb"))[0]; Phi=fr["Phi"][:2]; N=fr["W"]; rng=np.random.default_rng(1); Lk=np.linalg.cholesky(KG+1e-6*np.eye(NR)); cell=gemmi.UnitCell(*dat["3K0N"]["cell"]); FR=np.array(cell.frac.mat.tolist()); ORT=np.array(cell.orth.mat.tolist())
unit=lambda V:np.linalg.qr(np.atleast_2d(V).T)[0].T
def rnd(k): return unit(pr(np.array([(Lk@rng.normal(size=(NR,3))).T.ravel() for _ in range(k)])))
NUL=[rnd(2) for _ in range(2000)]; NU1=[rnd(1) for _ in range(2000)]
# symmetry copies
mates=[]
for o in GO:
    for sx in np.ndindex(3,3,3):
        t=np.array(sx)-1; X=((np.array(o.rot)/24@(FR@CA.T)).T+np.array(o.tran)/24+t)@ORT.T
        if np.linalg.norm(X-CA)<1e-3: continue
        if np.min(np.linalg.norm(X[:,None]-CA[None],axis=-1))<14: mates.append((X,ORT@(np.array(o.rot)/24)@FR))
def anm(cut,crystal):
    H=np.zeros((3*NR,3*NR)); idx=lambda i:[i,i+NR,i+2*NR]
    def add(i,j,d,Rm=None):
        g=np.outer(d,d)/(d@d); a,b=idx(i),idx(j); H[np.ix_(a,a)]+=g
        H[np.ix_(a,b)]-=g@(Rm if Rm is not None else np.eye(3))
    for i in range(NR):
        for j in range(NR):
            d=CA[j]-CA[i]
            if i!=j and d@d<cut**2: add(i,j,d)
        if crystal:
            for X,Rm in mates:
                dd=X-CA[i]
                for j in np.where((dd**2).sum(1)<cut**2)[0]: add(i,j,dd[j],Rm)
    H=(H+H.T)/2; w,V=np.linalg.eigh(H); k=6 if not crystal else 3; return w[k:],V[:,k:].T
ov=lambda A,B:float(((A@B.T)**2).sum()/len(A))
A_=unit(Phi)
for crystal in(0,1):
    for cut in(10,13,15):
        w,V=anm(cut,crystal); r=[]
        for m in(10,20,40):
            Bm=unit(pr(V[:m])) if m<3*NR else V; o=ov(A_,Bm); n=np.array([ov(x,Bm) for x in NUL]); r.append("%d: %.2f vs %.2f (95%% %.2f) p %.3f"%(m,o,n.mean(),np.percentile(n,95),(n>=o).mean()))
        one=[]
        for k in range(2): Bm=unit(pr(V[:20])); o=ov(A_[k:k+1],Bm); n=np.array([ov(x,Bm) for x in NU1]); one.append("mode %d %.2f p %.3f"%(k+1,o,(n>=o).mean()))
        # thermal amplitude per residue
        msf=(V.reshape(-1,3,NR)**2/w[:,None,None]).sum((0,1)); am=(A_.reshape(2,3,NR)**2).sum((0,1)); na=np.array([np.corrcoef(np.sqrt((x.reshape(2,3,NR)**2).sum((0,1))),np.sqrt(msf))[0,1] for x in NUL]); c=np.corrcoef(np.sqrt(am),np.sqrt(msf))[0,1]
        print("network","crystal" if crystal else "alone",cut,"A | overlap of the two modes with lowest",r,one,"| amplitude per residue r %.2f, random 95%% %.2f p %.3f"%(c,np.percentile(na,95),(na>=c).mean()),flush=True)
B=np.array([np.mean([a[5] for a in A0 if a[0]==r and a[2] in("N","CA","C")]) for r in BYR]); am=np.sqrt((A_.reshape(2,3,NR)**2).sum((0,1))); na=np.array([np.corrcoef(np.sqrt((x.reshape(2,3,NR)**2).sum((0,1))),B)[0,1] for x in NUL]); print("amplitude against backbone B of the model: r %.2f p %.3f"%(np.corrcoef(am,B)[0,1],(na>=np.corrcoef(am,B)[0,1]).mean()))
ct=np.array([min(np.linalg.norm(X-c,axis=1).min() for X,_ in mates) for c in CA]); print("closest symmetry CA of the moving segments",{k:round(float(ct[[BYR.index(r) for r in v]].min()),1) for k,v in {"41-46":range(41,47),"103-107":range(103,108),"13-15":range(13,16),"68-74":range(68,75),"137-138":(137,138)}.items()},"median all %.1f"%np.median(ct),"amplitude against contact distance r %.2f"%np.corrcoef(am,ct)[0,1])
# refined coordinates
f={os.path.basename(p)[:4].upper():p for p in glob.glob("rcsb_pdb/**/*",recursive=True) if p.lower().endswith((".cif",".cif.gz",".pdb",".pdb.gz"))}; print("coordinate files",len(f))
def ca_of(p):
    st=gemmi.read_structure(f[p]); ch=[c for c in st[0] if len(c)>100][0]; d={}
    for r in ch:
        a=[x for x in r if x.name=="CA" and x.element.name=="C"]
        if a: d[r.seqid.num]=np.average([[x.pos.x,x.pos.y,x.pos.z] for x in a],axis=0,weights=[max(x.occ,1e-3) for x in a])
    return np.array([d.get(r,[np.nan]*3) for r in BYR])
def disp(p):
    x=ca_of(p); ok=~np.isnan(x).any(1); a,b=x[ok]-x[ok].mean(0),CA[ok]-CA[ok].mean(0); u,_,v=np.linalg.svd(a.T@b); Rm=u@np.diag([1,1,np.sign(np.linalg.det(u@v))])@v; y=np.full_like(x,np.nan); y[ok]=a@Rm+CA[ok].mean(0); d=y-CA; d[~ok]=0; return d.T.ravel()
print("ca rms check",{p:round(float(np.sqrt((disp(p)**2).sum()/NR)),3) for p in("4YUO","3K0M","5F66")})
six=np.array([disp(p) for p in WT6]); six=pr(six-six.mean(0)); print("warp field against refined C-alpha differences of the same crystal, r",[round(float(np.corrcoef(N[n],six[n])[0,1]),2) for n in range(6)],"random 95%% %.2f"%np.percentile([abs(np.corrcoef(x[0],six[2])[0,1]) for x in NU1],95),"rms of refined differences A",np.sqrt((six**2).sum(1)/NR).round(3).tolist())
cry=np.mean([disp(p) for p in f if p.startswith("5KU") and p!="5KUZ"],0); names=["4YU"+c for c in "GHIJKLMNOP"]+["3K0M","3K0Q"]; O_=np.array([disp(p) for p in names]+[cry]); O_=pr(O_-O_.mean(0)); T=np.array([100,150,180,240,260,280,300,310,273,273,100,100,100])
for lab,sel in(("all 13",np.ones(13,bool)),("240 K and above, 7",T>=240)):
    Q=pr(O_[sel]-O_[sel].mean(0)); sv,Vt=np.linalg.svd(Q,full_matrices=False)[1:]; 
    for m in(2,3,4): o=ov(A_,Vt[:m]); n=np.array([ov(x,Vt[:m]) for x in NUL]); print("independent crystals",lab,"first",m,"components (%.0f%% of variance): overlap %.3f vs %.3f (95%% %.3f) p %.4f"%(100*(sv[:m]**2).sum()/(sv**2).sum(),o,n.mean(),np.percentile(n,95),(n>=o).mean()))
    for k in range(2):
        v=((Q@A_[k])**2).sum()/(Q**2).sum(); n=np.array([((Q@x[0])**2).sum() for x in NU1])/(Q**2).sum(); print("   mode",k+1,"carries %.3f of the coordinate variance, random %.3f (95%% %.3f) p %.4f"%(v,n.mean(),np.percentile(n,95),(n>=v).mean()),"coefficients 0.001 A",(1000*(Q@A_[k])/np.sqrt(NR)).round(0).tolist())

# ---- per-crystal values of the refit
F=fr; W=F["W"]-F["W"].mean(0); P3=modes(W,3); co=W@P3.T/NR; old=unit(dc["Phi"][:2]); print("overlap with the earlier pair %.2f"%ov(A_,old),"variance of the field in modes",((np.linalg.svd(W,compute_uv=False)**2)/(W**2).sum()).round(2).tolist())
c=F["c"]; St=c[:,10:]; Sf=St@STR; cells=np.array([np.load(OUT/"stage1"/(p+".npz"))["cell"][:3] for p in WT6]); cs=cells/cells.mean(0)-1; E=np.array([[x[0]/15,x[1]/15,x[2]/15] for x in St]); E=E-E.mean(0); r=np.corrcoef(E.ravel(),cs.ravel())[0,1]; sl=(E*cs).sum()/(cs**2).sum(); print("strain against cell r %.2f slope %.2f"%(r,sl))
for n,p in enumerate(WT6): print(p,"strain rms %.1f"%(1000*np.sqrt((Sf[n]**2).sum()/NR)),"modes",(1000*abs(co[n])).round(1).tolist(),"signed",(1000*co[n]).round(1).tolist(),"field rms %.1f"%(1000*np.sqrt((W[n]**2).sum()/NR)))
idx=lambda a,b:[BYR.index(r) for r in range(a,b+1)]
for k,(a,b) in enumerate((((41,46),(103,107)),((13,15),(68,74)))):
    u=P3[k].reshape(3,NR).T*abs(co[:,k]).max(); print("mode",k+1,"segments apart %.3f A"%np.linalg.norm(u[idx(*a)].mean(0)-u[idx(*b)].mean(0)),"in",WT6[abs(co[:,k]).argmax()],"largest residues",[BYR[i] for i in np.argsort(-np.linalg.norm(u,axis=1))[:14]])
t=T[:10].astype(float); Kc=O_[:10]-O_[:10].mean(0); C=1000*(Kc@A_.T)/np.sqrt(NR); from scipy.stats import spearmanr
for k in range(2): n_=np.array([((Kc@x[0])**2).sum() for x in NU1]); v_=((Kc@A_[k])**2).sum(); print("ten crystals mode",k+1,C[:,k].round(1).tolist(),"rank r %.2f"%spearmanr(C[:,k],t)[0],"variance ratio %.1f p %.4f"%(v_/n_.mean(),(n_>=v_).mean()))
w,V=anm(13,1); ms=[2,5,10,15,20,30,40,60,80,100]; cur=[ov(A_,unit(pr(V[:m]))) for m in ms]; nu=np.array([[ov(x,B_) for x in NUL] for B_ in(unit(pr(V[:m])) for m in ms)]); print("crystal network",dict(zip(ms,np.round(cur,2).tolist())),"random mean",nu.mean(1).round(2).tolist(),"largest",nu.max(1).round(2).tolist())
pickle.dump(dict(C=C,t=t,ms=ms,cur=cur,nu=nu,P3=P3,co=co,W=W),open(OUT/"reml_final.pkl","wb"))
