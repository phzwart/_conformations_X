"""Mac1, 34 crystals without ligand: one series, movement then density, fitted to intensities. Reference model UCSF-P0110 for all crystals; two molecules per asymmetric unit, each with its own rigid motion, strain and smooth field.
Per crystal: scale per shell, B (overall, B-proportional, axial), two solvent terms, rigid motion, strain. Shared: common structure z, smooth modes, density components T. Crystal errors: common value and components integrated out."""
import os; os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import sys,json,pickle,re,time
sys.dont_write_bytecode=True
from pathlib import Path
HERE=Path(__file__).resolve().parent; PH="/home/claude/phzwart/phridge"; sys.path[:0]=[str(HERE),PH+"/src"]
import numpy as np,gemmi,torch
torch.set_num_threads(1)
import phridge.contrib.intensity_ll.low_rank_series as L
from phridge.contrib.intensity_ll.mli import log_likelihood_normal
DMIN=float(os.environ.get("MAC_DMIN","2.0")); DMAX=20.; NS=10; OUT=HERE/os.environ["RUNDIR"]; (OUT/"stage1").mkdir(parents=True,exist_ok=True)
DATA=HERE/"data"; IDS=[d for d in json.loads((HERE/"ids.json").read_text())]; SG=gemmi.SpaceGroup("P 43"); GO=SG.operations(); REFP=Path(os.environ["REFPDB"])
rst=gemmi.read_structure(str(REFP)); CELL=rst.cell
def atoms():
    A=[];W=[]
    for ch in rst[0]:
        for r in ch:
            for a in r:
                if a.element==gemmi.Element("H"): continue
                t=(ch.name,r.seqid.num,a.name,a.element.name,np.array(a.pos.tolist()),a.b_iso,a.occ)
                (W if r.name=="HOH" else A).append(t)
    return A,W
AT,WAT=atoms(); RES=list(dict.fromkeys((a[0],a[1]) for a in AT)); NR=len(RES); RI={r:i for i,r in enumerate(RES)}; CA=np.array([[a[4] for a in AT if (a[0],a[1])==r and a[2]=="CA"][0] for r in RES]); CH=np.array([r[0] for r in RES]); CEN={c:CA[CH==c].mean(0) for c in "AB"}
# ---------- stage 1: one model placed in every crystal
def place(d):
    st=gemmi.read_structure(str(DATA/d/(d+"_dimple_refined.pdb"))); P={}
    for c in "AB":
        q={r.seqid.num:np.array(r["CA"][0].pos.tolist()) for r in st[0][c] if r.find_atom("CA","*")}; k=[i for i in range(NR) if CH[i]==c and RES[i][1] in q]; X=CA[k]; Y=np.array([q[RES[i][1]] for i in k]); mx,my=X.mean(0),Y.mean(0); u,_,v=np.linalg.svd((X-mx).T@(Y-my)); S=np.diag([1,1,np.sign(np.linalg.det(u@v))]); Rm=(u@S@v).T; P[c]=(Rm,mx,my,float(np.sqrt((((X-mx)@Rm.T+my-Y)**2).sum(1).mean())))
    return st.cell,P
def fcalc(cell,P):
    st=gemmi.Structure(); st.cell=cell; st.spacegroup_hm="P 43"; mo=gemmi.Model(1); ca=np.array(CA)
    def put(name,L_):
        ch=gemmi.Chain(name); cur=None
        for a in L_:
            if cur is None or cur.seqid.num!=a[1]:
                if cur is not None: ch.add_residue(cur)
                cur=gemmi.Residue(); cur.name="HOH" if name=="S" else "ALA"; cur.seqid=gemmi.SeqId(a[1]," ")
            c=a[0] if a[0] in "AB" else CH[((ca-a[4])**2).sum(1).argmin()]; Rm,mx,my,_=P[c]; at=gemmi.Atom(); at.name=a[2]; at.element=gemmi.Element(a[3]); at.pos=gemmi.Position(*((a[4]-mx)@Rm.T+my)); at.b_iso=a[5]; at.occ=a[6]; cur.add_atom(at)
        ch.add_residue(cur); mo.add_chain(ch)
    put("A",[a for a in AT if a[0]=="A"]); put("B",[a for a in AT if a[0]=="B"]); put("S",WAT); st.add_model(mo); st.setup_entities()
    dc=gemmi.DensityCalculatorX(); dc.d_min=DMIN-.02; dc.rate=2; dc.set_grid_cell_and_spacegroup(st); dc.put_model_density_on_grid(st[0]); fc=gemmi.transform_map_to_f_phi(dc.grid).prepare_asu_data(dmin=DMIN-.01)
    g=gemmi.FloatGrid(); g.setup_from(st,spacing=.45); gemmi.SolventMasker(gemmi.AtomicRadiiSet.Cctbx).put_mask_on_float_grid(g,st[0]); fm=gemmi.transform_map_to_f_phi(g).prepare_asu_data(dmin=DMIN-.01)
    return [dict(zip(map(tuple,x.miller_array.tolist()),x.value_array)) for x in (fc,fm)]
def stage1(d):
    dest=OUT/"stage1"/(d+".npz")
    if dest.exists(): return
    from phridge.contrib.intensity_ll.ground_state import fit_crystal_nuisance
    from phridge.contrib.intensity_ll.stein import equal_count_shells
    t0=time.time(); m=gemmi.read_mtz_file(str(DATA/d/(d+"_original.mtz"))); m.ensure_asu(); a=np.array(m.array); Lb=m.column_labels(); i=[k for k,l in enumerate(Lb) if l.startswith("IMEAN")][0]; h=a[:,:3].astype(int); I,s=a[:,i].astype(float),a[:,i+1].astype(float); cell,P=place(d); dd=np.asarray(m.make_d_array(),float); k=np.isfinite(I)&np.isfinite(s)&(s>0)&(dd>=DMIN)&(dd<=DMAX)&~np.array([GO.is_systematically_absent(x) for x in h.tolist()]); h,I,s,dd=h[k],I[k],s[k],dd[k]
    cell=m.cell; fc,fm=fcalc(cell,P); ok=np.array([tuple(x) in fc for x in h.tolist()]); h,I,s,dd=h[ok],I[ok],s[ok],dd[ok]; T=[tuple(x) for x in h.tolist()]; fc=np.array([fc[x] for x in T],complex); fm=np.array([fm[x] for x in T],complex); sc=h@np.array(cell.frac.mat.tolist()); eps=np.array([GO.epsilon_factor(x) for x in h.tolist()],float); cen=np.array([GO.is_reflection_centric(x) for x in h.tolist()]); sh=equal_count_shells(1/dd**2,NS); sw=np.array([np.mean(I[sh==q]/eps[sh==q]) for q in range(NS)])[sh]
    z4=np.array([[0,-1,0],[1,0,0],[0,0,1]],float); base=[np.linalg.matrix_power(z4,q) for q in range(4)]; rot=np.array(base+[-b for b in base])
    jf=Lb.index('FreeR_flag'); FM={tuple(x) for x in a[a[:,jf]==0][:,:3].astype(int).tolist()}; fr=np.array([x in FM for x in T]); r=fit_crystal_nuisance(I,s,eps,cen,sc,fc,fm,~fr,sh,NS,rot,sw)
    np.savez_compressed(dest,hkl=h,d=dd,I=I,sI=s,eps=eps,cen=cen,s_cart=sc,fc=fc,fmask=fm,sw=sw,shell=sh,G=r["G"],k=r["k"],k_sol=r["k_sol"],b_sol=r["b_sol"],sigma_a_shell=r["sigma_a_shell"],cell=np.array(cell.parameters),place_rms=[P[c][3] for c in "AB"])
    print(d,"n",len(I),"cell",np.round(cell.parameters[:3],2).tolist()[::2],"I/s %.1f"%np.median(I/s),"k_sol %.2f B_sol %.0f B %.1f"%(r["k_sol"],r["b_sol"],r["b_iso"]),"sigmaA",np.round(r["sigma_a_shell"],2).tolist()[::3],"placed to",np.round([P[c][3] for c in "AB"],3).tolist(),"%.0fs"%(time.time()-t0),flush=True)
src=open(PH+"/examples/datasets/mac1_ground_state.py").read(); exec(re.search(r"def build_matrix.*?(?=\ndef )",src,re.S).group(0))
# ---------- common matrices and first-order columns
def prep():
    f=OUT/"M.pkl"
    if f.exists(): return pickle.load(open(f,"rb"))
    M=build_matrix(IDS,NS,0.9); H=M["hkl"].astype(int); root=np.sqrt(M["eps"]*M["Sig"]); u=np.conj(M["phase"])/root; n=len(H); U=np.zeros((n,len(IDS)),complex)
    for j,d in enumerate(IDS):
        z=M["data"][d]; ix={tuple(h):i for i,h in enumerate(z["hkl"].tolist())}; q=np.array([ix.get(tuple(h),-1) for h in H.tolist()]); k=q>=0; v=z["fc"]+z["k_sol"]*np.exp(-z["b_sol"]/z["d"]**2/4)*z["fmask"]; U[k,j]=v[q[k]]*u[k]-M["ec"][k]
    for k in ("data","keys","idx"): M.pop(k)
    M["sZ"]=np.maximum(M["sZ"],1e-6); O=np.array(CELL.frac.mat.tolist()); s2=1/M["dref"]**2; q=s2/4; els={a[3] for a in AT}; FF={e:sum(a*np.exp(-b*q) for a,b in zip(gemmi.Element(e).it92.a,gemmi.Element(e).it92.b))+gemmi.Element(e).it92.c for e in els}; ops=[(np.array(o.rot)/24,np.array(o.tran)/24) for o in GO]; X=np.zeros((n,3,NR),complex); W=np.zeros((n,3,2),complex); B0=np.zeros(n,complex); Bp=np.zeros(n,complex); mb=np.mean([a[5] for a in AT]); HR=[(H@R,2j*np.pi*(H@R)@O,np.exp(2j*np.pi*(H@t))) for R,t in ops]
    for a in AT:
        x=O@a[4]; e=a[6]*FF[a[3]]*np.exp(-a[5]*q); d=0; f0=0
        for hR,g,ph in HR: z=e*np.exp(2j*np.pi*(hR@x))*ph; d=d+g*z[:,None]; f0=f0+z
        X[:,:,RI[a[0],a[1]]]+=d; c="AB".index(a[0]); r=a[4]-CEN[a[0]]
        for k in range(3): W[:,k,c]+=(np.cross(np.eye(3)[k],r)[None]*d).sum(1)/15
        B0-=q*f0; Bp-=q*f0*(a[5]-mb)
    X*=u[:,None,None]; W*=u[:,None,None]; sc=M["s_cart"]; ec=M["ec"].astype(complex); m=M["fmask"]*u*np.exp(-40*q); rig=[X[:,k][:,CH==c].sum(1) for c in "AB" for k in range(3)]+[W[:,k,c] for c in (0,1) for k in range(3)]
    R0=np.array([B0*u*3,Bp*u*.3,-(sc[:,2]**2-s2/3)*ec*2,m*.05,-m*q*2]).T; M["R0"]=R0; M["RG"]=np.array(rig).T; M["U"]=U; M["FS"]=X.reshape(n,-1).astype(np.complex64)
    pickle.dump(M,open(f,"wb"),protocol=4); return M
XC=np.array([CA[i]-CEN[CH[i]] for i in range(NR)])
P9=np.array([np.kron(np.eye(3)[i],XC[:,j]*(CH==c)/15) for c in "AB" for i in range(3) for j in range(3)]); PT=np.array([np.kron(np.eye(3)[i],(CH==c)*1.) for c in "AB" for i in range(3)]); QB=np.linalg.qr(np.r_[P9,PT].T)[0]; pr=lambda W:W-(W@QB)@QB.T
STR=np.array([(P9[9*c+3*i+j]+P9[9*c+3*j+i])/(2 if i==j else 1) for c in (0,1) for i,j in ((0,0),(1,1),(2,2),(0,1),(0,2),(1,2))])
D2=((CA[:,None]-CA[None])**2).sum(-1); SAME=CH[:,None]==CH[None]
def kern(tau,rc): return np.kron(np.eye(3),tau**2*np.exp(-D2/2/rc**2)*SAME)
def modes(W,Q): V=np.linalg.svd(W-W.mean(0),full_matrices=False)[2][:Q]; return V*np.sqrt(NR)
def newton(M,Zn,sn,x,D_,b,off):
    n=len(x); sh=M["shell"]; ce=L.Cells(np.arange(n),np.zeros(n,int),Zn,sn,M["cen"],sh,np.array([0]),np.arange(n),np.array([0]),1,1); _,g,h=L.cell_loglik(x,(D_,b,off.real,off.imag),ce,derivs=2); w=np.maximum(-h,1e-3); return np.clip(g/w,-3,3),w
def post(X,V,ob,A,lam):
    K=A.shape[1]; G=np.c_[np.ones(len(A)),A]; iv=np.where(ob,1/V,0); P=np.einsum("nk,hn,nl->hkl",G,iv,G,optimize=True); P[:,0,0]+=1e-3
    if K: P[:,range(1,K+1),range(1,K+1)]+=1/lam
    b=(iv*X)@G; cov=np.linalg.inv(P); return np.einsum("hkl,hl->hk",cov,b),cov,G
def em(X,Ms,ob,kap,sh,bt,A,lam,it=12):
    """crystal errors per shell, loadings, component variances per shell; common value and components integrated out"""
    N=X.shape[1]; K=A.shape[1]
    for _ in range(it):
        kb=kap[:,None]*bt[sh]; V=kb+Ms; th,cov,G=post(X,V,ob,A,lam[sh]); r=X-th@G.T; gc=np.einsum("nk,hkl,nl->hn",G,cov,G,optimize=True); Ed=(kb/V)**2*(r**2+gc)+kb*Ms/V; e=np.where(ob,Ed/kap[:,None],0); nb=np.array([(e[sh==s].sum(0)+20*e[sh==s].sum()/ob[sh==s].sum())/(ob[sh==s].sum(0)+20) for s in range(NS)]); bt=np.maximum(nb,1e-6)
        if K:
            iv=np.where(ob,1/V,0); T=th[:,1:]; z=th[:,0]; A2=np.zeros_like(A)
            for n in range(N):
                w=iv[:,n]; S=np.einsum("h,hk,hl->kl",w,T,T)+np.einsum("h,hkl->kl",w,cov[:,1:,1:]); q=(w[:,None]*(T*(X[:,n]-z)[:,None]-cov[:,1:,0])).sum(0); A2[n]=np.linalg.solve(S+np.eye(K)*1e-9,q)
            A=A2-A2.mean(0); s=np.sqrt((A**2).mean(0)); A=A/s; T=T*s; lam=np.array([np.maximum(((T[sh==q_]**2)+np.diagonal(cov,axis1=1,axis2=2)[sh==q_][:,1:]*s**2).mean(0),1e-7) for q_ in range(NS)])
    V=kap[:,None]*bt[sh]+Ms; th,cov,_=post(X,V,ob,A,lam[sh]); return th,cov,bt,A,lam
class Box:
    def __init__(s,**d): s.__dict__.update(d)
def fit(M,tr,K,move=True,ker=None,outer=5,warm=None,verbose=False,Z=None):
    """move False: scale, B, solvent only; 'rigid': plus rigid motion and strain; True: plus a smooth field per crystal"""
    Z=M["Zo"] if Z is None else Z; sh=M["shell"]; N=len(tr); ob=M["obs"][:,tr]; kap=np.where(M["cen"],1.,.5); FS=M["FS"]; R1=np.c_[M["R0"],M["RG"],FS@STR.T] if move else M["R0"]; Fr=np.asarray(FS.real,float) if move is True else None
    if warm is None: z=M["ec"].copy(); g=np.ones(NS); D=np.ones((NS,N)); bt=np.full((NS,N),.03); c=np.zeros((N,R1.shape[1])); W=np.zeros((N,3*NR))
    else: z,g,D,bt,c,W=[np.array(warm.__dict__[k]) for k in ("z","g","D","bt","c","W")]
    A=np.random.default_rng(1).normal(size=(N,K)); A=A-A.mean(0); lam=np.full((NS,K),1e-3); T=np.zeros((len(sh),K)); cov=np.zeros((len(sh),1+K,1+K)); XX=np.c_[tuple((sh==s)*1. for s in range(NS))]
    for it in range(outer):
        gs=g[sh]; OF=np.zeros((len(sh),N),complex)
        for k,m in enumerate(tr): OF[:,k]=((M["U"][:,m] if move else M["U"][:,m]*0)+R1@c[k]+(FS@W[k] if move is True else 0))*gs
        for inner in range(3 if it==0 and warm is None else 2):
            X=np.zeros((len(sh),N)); Ms=np.ones_like(X)
            for k,m in enumerate(tr): x=z+T@A[k]; b=bt[sh,k]*D[sh,k]**2; y,w=newton(M,Z[:,m],M["sZ"][:,m],x,D[sh,k],b,OF[:,k]); X[:,k]=x+y; Ms[:,k]=np.maximum(1/w-kap*bt[sh,k],1e-6)
            if K and inner==0 and it==0:       # start loadings from the residuals
                r=np.where(ob,X-z[:,None],0); r=r-r.mean(1,keepdims=True); l,v=np.linalg.eigh(r.T@r); A=v[:,::-1][:,:K]*np.sqrt(N); A=A-A.mean(0)
            th,cov,bt,A,lam=em(X,Ms,ob,kap,sh,bt,A,lam,12 if it<outer-1 else 25); z=th[:,0]; T=th[:,1:]
        g=np.array([(z[sh==s]*M["ec"][sh==s]).sum()/(M["ec"][sh==s]**2).sum() for s in range(NS)]); gs=g[sh]; dD=np.zeros_like(D); dc=np.zeros_like(c); Wn=np.zeros_like(W)
        for k,m in enumerate(tr):
            o=ob[:,k]; off=((M["U"][:,m] if move else M["U"][:,m]*0)+R1@c[k]+(FS@W[k] if move is True else 0))*gs; x=z+T@A[k]; y,w=newton(M,Z[:,m],M["sZ"][:,m],x,D[sh,k],bt[sh,k]*D[sh,k]**2,off); w=np.where(o,1/(1/w+cov[:,0,0]),0); Nu=np.c_[XX*x[:,None],R1.real*gs[:,None]]; n0=Nu.shape[1]
            if move is True and it>0:
                y2=y+(Fr@W[k])*gs; sw=np.sqrt(w)[:,None]; B=np.c_[Nu,Fr*gs[:,None]]*sw; G=B.T@B; q=B.T@(y2*sw[:,0]); Q=np.linalg.solve(G[:n0,:n0]+1e-7*np.eye(n0)*np.trace(G[:n0,:n0])/n0,np.c_[G[:n0,n0:],q[:n0]]); Gs=G[n0:,n0:]-G[n0:,:n0]@Q[:,:-1]; qs=q[n0:]-G[n0:,:n0]@Q[:,-1]; v=(((y2*sw[:,0])**2).sum()-q[:n0]@Q[:,-1])/o.sum(); Wn[k]=ker@np.linalg.solve(Gs@ker/v+np.eye(3*NR),qs/v)
            s_=w[:,None]*Nu; G=Nu.T@s_; b=np.linalg.solve(G+1e-6*np.eye(n0)*np.diag(G).clip(1e-9),s_.T@y); dD[:,k]=b[:NS]; dc[k]=b[NS:]
        if move is True and it>0: Wn=pr(Wn); W=Wn-Wn.mean(0)
        c=c+dc-dc.mean(0); dD-=dD.mean(1,keepdims=True); D=D*(1+np.clip(dD,-.1,.1))
        if verbose: print("  round",it,"max dc %.4f"%abs(dc-dc.mean(0)).max(),"rms field A %.4f"%np.sqrt((W**2).sum(1)/NR).mean(),"errors",np.round(np.median(bt,1),4).tolist()[::3],flush=True)
    return Box(z=z,T=T,A=A,D=D,bt=bt,c=c,W=W,g=g,lam=lam,cov=cov,gsc=g[sh],tr=list(tr),move=move)
GH=np.polynomial.hermite.hermgauss(9)
def loglik(M,Zn,sn,m,sd,D_,b,ur,ui,r,one=False):
    s2=D_**2+b; sA=np.clip(D_/np.sqrt(s2),1e-4,.99995); T_=torch.as_tensor; o=[]
    if one: e=np.sqrt((m+ur)**2+ui**2+1e-10); return log_likelihood_normal(T_(e[r]),T_(sA[r]),T_((Zn/s2)[r]),T_((sn/s2)[r]),T_(M['cen'][r])).numpy()-np.log(s2[r])
    for x_,w_ in zip(*GH): e=np.sqrt((m+np.sqrt(2)*sd*x_+ur)**2+ui**2+1e-10); o.append(log_likelihood_normal(T_(e[r]),T_(sA[r]),T_((Zn/s2)[r]),T_((sn/s2)[r]),T_(M["cen"][r])).numpy()-np.log(s2[r])+np.log(w_/np.sqrt(np.pi)))
    o=np.array(o); mx=o.max(0); return mx+np.log(np.exp(o-mx).sum(0))
def score(M,F,n,Rm,K,Z=None,T=None,covT=None,iters=7,U=None):
    """left-out crystal n: scale, error, nuisances and coefficients from one half of its reflections (Newton on the intensity likelihood), full predictive likelihood on the other half"""
    Z=M["Zo"] if Z is None else Z; sh=M["shell"]; ob=M["obs"][:,n]; half=np.random.default_rng(8).random(len(sh))<.5; Zn,sn=Z[:,n],M["sZ"][:,n]; T=F.T[:,:K] if T is None else T; K=T.shape[1]; gs=F.gsc; Un=(M["U"][:,n] if U is None else U)*gs; E=[];P=[]; XX=np.c_[tuple((sh==s)*1. for s in range(NS))]; Rg=Rm*gs[:,None]; kap=np.where(M["cen"],1.,.5)
    for a_,b_ in ((half,~half),(~half,half)):
        r=np.nonzero(a_&ob)[0]; e=np.nonzero(b_&ob)[0]; D=np.ones(NS); be=np.full(NS,.02); c=np.zeros(Rm.shape[1]); a=np.zeros(K)
        for it in range(iters):
            x=F.z+T@a; off=Un+Rg@c; vv=F.cov[:,0,0]+(((covT if covT is not None else np.diagonal(F.cov,axis1=1,axis2=2)[:,1:1+K])@a**2) if K else 0); y,w=newton(M,Zn,sn,x,D[sh],be[sh],off); w=1/(1/w+vv); B=np.c_[XX*x[:,None],Rg.real,T]; s_=w[r][:,None]*B[r]; G=B[r].T@s_; q=np.linalg.solve(G+1e-6*np.diag(np.diag(G)+1e-9),s_.T@y[r]); st=1. if it else .7
            D*=1+np.clip(q[:NS],-.3,.3)*st; c+=st*q[NS:NS+len(c)]; a+=st*q[NS+len(c):]
            if it in (0,2,4,iters-1):
                x=F.z+T@a; off=Un+Rg@c; gd=np.exp(np.linspace(-1.6,1.6,9)*(1 if it<4 else .35)); lv=np.array([np.bincount(sh[r],loglik(M,Zn,sn,x,None,D[sh],np.maximum(be*f,1e-6)[sh]+D[sh]**2*vv,off.real,off.imag,r,True),NS) for f in gd]); be=np.maximum(be*gd[lv.argmax(0)],1e-6)
        ll=loglik(M,Zn,sn,x,np.sqrt(np.maximum(vv,1e-12)),D[sh],be[sh],off.real,off.imag,e); E.append(ll.mean()); P.append((a.copy(),c.copy(),D.copy(),be.copy()))
    return float(np.mean(E)),P
