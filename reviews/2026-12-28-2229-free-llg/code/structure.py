
"""One shared structure refined against the pooled intensities of all crystals, 1.05 A. Coordinates, then isotropic B, with solvent and scale refreshed. phridge: structure factors, gradients, intensity likelihood. cctbx: restraints. Free reflections are used for nothing but the printed scores."""
import os,sys,json,time,pickle
W=os.environ["CS_WORKDIR"]+"/.cache"; R=W+"/fit32"; os.environ["MMTBX_CCP4_MONOMER_LIB"]=W+"/geostd"; os.environ["CLIBD_MON"]=W+"/geostd/"
PH="/home/claude/phzwart/phridge"; sys.path[:0]=[R,PH+"/src"]; sys.dont_write_bytecode=True
import numpy as np,gemmi,torch; torch.set_num_threads(2)
from scipy.optimize import minimize,least_squares
from phridge.sfcalc.engine.engine import StructureFactorEngine,ScatteringModel,EngineParams
import phridge.contrib.intensity_ll.low_rank_series as L
IDS=json.load(open(R+"/ids.json")); SG=gemmi.SpaceGroup("P 43"); GO=SG.operations(); DMIN=1.05; NSH=20
def pool():
    f=R+"/pool.npz"
    if os.path.exists(f): z=np.load(f); return {k:z[k] for k in z.files}
    H={};D=[];cells=[]
    for d in IDS:
        m=gemmi.read_mtz_file(f"{R}/data/{d}/{d}_original.mtz"); m.ensure_asu(); a=np.array(m.array); l=m.column_labels(); i,s,fr=[a[:,l.index(k)] for k in("IMEAN","SIGIMEAN","FreeR_flag")]; k=np.isfinite(i)&np.isfinite(s)&(s>0); h=[tuple(x) for x in a[k][:,:3].astype(int).tolist()]; D.append((np.array([H.setdefault(x,len(H)) for x in h]),i[k].astype(float),s[k].astype(float),fr[k]==0)); cells.append(m.cell.parameters)
    n=len(H); hkl=np.array(list(H)); cell=np.mean(cells,0); U=gemmi.UnitCell(*cell); ss=(hkl@np.array(U.frac.mat.tolist())); s12=(ss[:,:2]**2).sum(1); s3=ss[:,2]**2; d=1/np.sqrt(s12+s3); keep=np.array([not GO.is_systematically_absent(x) for x in hkl.tolist()])&(d>=DMIN)&(d<=40)
    fr=np.zeros(n,bool); N=len(IDS); I=np.full((n,N),np.nan); S=I.copy()
    for j,(ix,i,s,f_) in enumerate(D): I[ix,j]=i; S[ix,j]=s; fr[ix[f_]]=True
    edges=np.quantile(1/d[keep]**2,np.linspace(0,1,31)[1:-1]); sh=np.digitize(1/d**2,edges); mean=I[:,0].copy(); mean=np.where(np.isfinite(mean),mean,np.nanmean(I,1)); P=np.zeros_like(I)
    for it in range(4):
        J=np.zeros_like(I)
        for j in range(N):
            ok=np.isfinite(I[:,j])&np.isfinite(mean)&(mean>5*S[:,j])&(I[:,j]>5*S[:,j])&~fr&keep; A=np.c_[np.ones(n),s12,s3]; y=np.log(mean[ok]/I[ok,j]); b=np.linalg.lstsq(A[ok],y,rcond=None)[0]; g=np.exp(A@b); q=np.array([(mean[ok&(sh==t)]*(I[:,j]*g)[ok&(sh==t)]).sum()/((I[:,j]*g)[ok&(sh==t)]**2).sum() for t in range(30)]); g=g*q[sh]; J[:,j]=I[:,j]*g; P[:,j]=S[:,j]*g
        w=1/(P**2+(.03*np.abs(J))**2); w=np.where(np.isfinite(J),w,0); mean=np.nansum(w*np.nan_to_num(J),1)/w.sum(1)
    cnt=np.isfinite(J).sum(1); sd=np.sqrt(np.nansum(w*(np.nan_to_num(J)-mean[:,None])**2,1)/w.sum(1)/np.maximum(cnt-1,1)); sg=np.maximum(sd,1/np.sqrt(w.sum(1))); k=keep&(cnt>=.8*N); o=dict(hkl=hkl[k],I=mean[k],s=sg[k],free=fr[k],cell=cell,rsd=np.nanmedian(np.abs(J-mean[:,None])[k]/mean[k][:,None])); np.savez(f,**o); return o
class Str:
    def __init__(s,pdb):
        z=pool(); s.hkl=z["hkl"]; s.free=z["free"]; s.cell=gemmi.UnitCell(*z["cell"]); s.O=np.array(s.cell.orth.mat.tolist()); s.Fr=np.array(s.cell.frac.mat.tolist()); s.sv=s.hkl@s.Fr; s.s2=(s.sv**2).sum(1); s.n=len(s.hkl); s.eps=np.array([GO.epsilon_factor(x) for x in s.hkl.tolist()],float); s.cen=np.array([GO.is_reflection_centric(x) for x in s.hkl.tolist()]); e=np.quantile(s.s2,np.linspace(0,1,NSH+1)[1:-1]); s.sh=np.digitize(s.s2,e); s.I=z["I"]; s.sI=z["s"]
        s.pdb=pdb; import iotbx.pdb,mmtbx.model; from libtbx.utils import null_out; from cctbx.array_family import flex; s.flex=flex
        st=gemmi.read_structure(pdb); c0=st.cell; at=[(c.name,r,a) for c in st[0] for r in c for a in r]; s.names=[(c,r.name,r.seqid.num,a.name) for c,r,a in at]; s.el=np.array([a.element.name for _,_,a in at]); x=np.array([a.pos.tolist() for _,_,a in at])@np.array(c0.frac.mat.tolist()).T; s.x=x@s.O.T; s.B=np.array([a.b_iso for _,_,a in at]); s.occ=np.array([a.occ for _,_,a in at]); s.wat=np.array([n[1]=="HOH" for n in s.names])
        st.cell=s.cell; 
        for (_,_,a),p in zip(at,s.x): a.pos=gemmi.Position(*p)
        s.st=st; t=st.make_pdb_string(); s.m=mmtbx.model.manager(model_input=iotbx.pdb.input(source_info=None,lines=flex.split_lines(t)),log=null_out()); s.m.process(make_restraints=True); s.g=s.m.get_restraints_manager().geometry; hs=[(a.parent().parent().parent().id.strip(),a.parent().parent().resseq_as_int(),a.name.strip()) for a in s.m.get_hierarchy().atoms()]; pos={(c,q,nm):i for i,(c,_,q,nm) in enumerate(s.names)}; s.perm=np.array([pos[k] for k in hs]); assert sorted(s.perm.tolist())==list(range(len(s.names)))
        bp=[tuple(p.i_seqs) for p in s.g.pair_proxies(sites_cart=s.m.get_sites_cart()).bond_proxies.simple]; ap=[(p.i_seqs[0],p.i_seqs[2]) for p in s.g.angle_proxies]; s.pB=np.array([(s.perm[i],s.perm[j],.2) for i,j in bp]+[(s.perm[i],s.perm[j],.3) for i,j in ap])
        T=sorted(set(s.el)); tb=[gemmi.Element(t).it92 for t in T]; s.eng=None; ops=list(GO); N=len(s.x)
        mod=ScatteringModel(unit_cell=tuple(z["cell"]),sites_frac=s.x@s.Fr.T,occupancy=s.occ,u_iso=s.B/(8*np.pi**2),u_star=np.zeros((N,6)),anisotropic=np.zeros(N,bool),fp=np.zeros(N),fdp=np.zeros(N),type_index=np.array([T.index(e) for e in s.el]),gauss_a=np.array([t.a for t in tb]),gauss_b=np.array([t.b for t in tb]),gauss_c=np.array([t.c for t in tb]),rot=np.array([np.array(o.rot)/24 for o in ops]),trans=np.array([np.array(o.tran)/24 for o in ops]))
        s.eng=StructureFactorEngine(mod,s.hkl,EngineParams(d_min=DMIN*.995)); s.k=np.array([1.,0.,0.,.35,40.]); s.solvent()
        s.Sig=np.array([np.mean((s.I/s.eps)[s.sh==t]) for t in range(NSH)])[s.sh]; s.root=np.sqrt(s.eps*s.Sig); s.Z=s.I/s.eps/s.Sig; s.sZ=np.maximum(s.sI/s.eps/s.Sig,1e-6); s.D=np.full(NSH,.95); s.b=np.full(NSH,.1)
    def fc(s,x=None,B=None): m=s.eng.model; m.sites_frac=(s.x if x is None else x)@s.Fr.T; m.u_iso=(s.B if B is None else B)/(8*np.pi**2); return s.eng.f_calc_numpy()
    def solvent(s):
        for a,p,b in zip([a for c in s.st[0] for r in c for a in r],s.x,s.B): a.pos=gemmi.Position(*p); a.b_iso=float(b)
        s.st.spacegroup_hm="P 43"; g=gemmi.FloatGrid(); g.setup_from(s.st,spacing=.45); gemmi.SolventMasker(gemmi.AtomicRadiiSet.Cctbx).put_mask_on_float_grid(g,s.st[0]); f=gemmi.transform_map_to_f_phi(g).prepare_asu_data(dmin=2.0); q=dict(zip(map(tuple,f.miller_array.tolist()),f.value_array)); s.fm=np.array([q.get(tuple(h),0) for h in s.hkl.tolist()],complex)
    def K(s,k): return np.exp(k[0]-(k[1]*(s.sv[:,:2]**2).sum(1)+k[2]*s.sv[:,2]**2)/4)
    def model(s,Fc,k=None): k=s.k if k is None else k; return s.K(k)*(Fc+k[3]*np.exp(-k[4]*s.s2/4)*s.fm)
    def scale(s,Fc):
        Fo=np.sqrt(np.maximum(s.I,0)); w=~s.free; r0=np.array([np.mean(Fo[s.sh==t]) for t in range(NSH)])[s.sh]; s.k[0]=np.log((Fo*np.abs(Fc))[w].sum()/(np.abs(Fc)[w]**2).sum()) if s.k[0]==1. else s.k[0]
        f=lambda k:((np.abs(s.model(Fc,k))-Fo)/r0)[w]; s.k=least_squares(f,s.k,bounds=([-20,-30,-30,0,5],[20,30,30,1,150]),x_scale=[.01,.1,.1,.02,5],loss="soft_l1",f_scale=.2).x
        E=np.abs(s.model(Fc))/s.root; 
        for t in range(NSH):
            q=np.nonzero(w&(s.sh==t))[0]
            def nl(p): return -s.ll(E,np.exp(p[0]),np.exp(p[1]),q)[0].mean()
            o=minimize(nl,[np.log(s.D[t]),np.log(s.b[t])],method="Nelder-Mead",options=dict(xatol=2e-3,fatol=1e-5,maxiter=80)); s.D[t],s.b[t]=np.exp(o.x)
    def ll(s,E,D,b,q,der=0):
        """phridge intensity likelihood: true amplitude integrated out under Gaussian error on the intensity. Starting points kept by phridge are cleared, since the reflections change between calls"""
        import phridge.contrib.intensity_ll.mli as M; M.clear_mode_cache()
        n=len(q); c=L.Cells(np.arange(n),np.zeros(n,int),s.Z[q],s.sZ[q],s.cen[q],s.sh[q]*0,np.array([0]),np.arange(n),np.array([0]),1,1); o=np.ones(n); r=L.cell_loglik(E[q],(o*D,o*b),c,derivs=der)
        r=(r,) if der==0 else r; assert len(r[0])==n; return r
    def score(s,Fc):
        F=np.abs(s.model(Fc)); Fo=np.sqrt(np.maximum(s.I,0)); r=lambda q:np.abs(Fo-F)[q].sum()/Fo[q].sum(); lo=1/np.sqrt(s.s2)>=2.5; E=F/s.root; l=lambda q:s.ll(E,s.D[s.sh][q],s.b[s.sh][q],np.nonzero(q)[0])[0].mean(); return dict(R=r(~s.free),Rf=r(s.free),R25=r(~s.free&lo),Rf25=r(s.free&lo),LL=l(~s.free),LLf=l(s.free))
    def dq(s,Fc):
        M=s.model(Fc); q=np.nonzero(~s.free)[0]; E=np.abs(M)/s.root; l,g=s.ll(E,s.D[s.sh][q],s.b[s.sh][q],q,1); G=np.zeros(s.n,complex); G[q]=-g/s.root[q]*np.exp(1j*np.angle(M[q])); return -l.sum(),G*s.K(s.k)
    def geo(s,x):
        e=s.g.energies_sites(sites_cart=s.flex.vec3_double(x[s.perm]),compute_gradients=True); G=np.zeros_like(x); G[s.perm]=e.gradients.as_double().as_numpy_array().reshape(-1,3); return e.target/2,G/2,e
    def sites(s,it=40):
        c=np.sqrt(s.B/s.B.mean())[:,None]*.01/ .3; x0=s.x.copy(); n=[0]
        def f(p):
            x=x0+p.reshape(-1,3)*c; q,G=s.dq(s.fc(x)); g=s.eng.gradients(G)["site_frac"]@s.Fr; e,ge,_=s.geo(x); n[0]+=1; return q+e,((g+ge)*c).ravel()
        o=minimize(f,np.zeros(x0.size),jac=True,method="L-BFGS-B",options=dict(maxiter=it,maxcor=12)); s.x=x0+o.x.reshape(-1,3)*c; return n[0],np.sqrt(((s.x-x0)**2).sum(1).mean())
    def bs(s,it=30):
        i,j,sg=s.pB[:,0].astype(int),s.pB[:,1].astype(int),s.pB[:,2]; l0=np.log(s.B); n=[0]
        def f(p):
            l=l0+p*.05; B=np.exp(l); q,G=s.dq(s.fc(None,B)); g=s.eng.gradients(G)["u_iso"]/(8*np.pi**2)*B; d=(l[i]-l[j])/sg; e=.5*(d*d).sum(); np.add.at(g,i,d/sg); np.add.at(g,j,-d/sg); n[0]+=1; return q+e,g*.05
        o=minimize(f,np.zeros(len(l0)),jac=True,method="L-BFGS-B",bounds=[((np.log(2.)-a)/.05,(np.log(120.)-a)/.05) for a in l0],options=dict(maxiter=it,maxcor=12)); s.B=np.exp(l0+o.x*.05); return n[0],np.sqrt(((s.B-np.exp(l0))**2).mean())
    def save(s,f): s.solvent(); s.st.write_pdb(f)
def show(t,s,Fc,t0):
    q=s.score(Fc); e=s.geo(s.x)[2]; print("%-14s R %.4f free %.4f | to 2.5 A R %.4f free %.4f | LL %.4f free %.4f | bonds %.4f angles %.2f | B %.1f ksol %.2f Bsol %.0f | %.0fs"%(t,q["R"],q["Rf"],q["R25"],q["Rf25"],q["LL"],q["LLf"],e.bond_deviations()[2],e.angle_deviations()[2],s.B.mean(),s.k[3],s.k[4],time.time()-t0),flush=True); return q
if __name__=="__main__":
    inp,out,nc=sys.argv[1],sys.argv[2],int(sys.argv[3]); t0=time.time(); s=Str(inp); print("reflections",s.n,"free",s.free.sum(),"atoms",len(s.x),"cell",s.cell,"stamp",s.eng._stamp_kind(),"%.0fs"%(time.time()-t0),flush=True)
    Fc=s.fc(); print("one structure factor pass %.1fs"%(time.time()-t0),flush=True); s.scale(Fc); H=[show("start",s,Fc,t0)]
    if len(sys.argv)>4:      # gradient check
        q,G=s.dq(Fc); g=s.eng.gradients(G); rg=np.random.default_rng(0); v=rg.normal(size=s.x.shape); a=(s.dq(s.fc(s.x+1e-3*v))[0]-s.dq(s.fc(s.x-1e-3*v))[0])/2e-3; print("site gradient, numeric over analytic %.4f"%(a/((g["site_frac"]@s.Fr)*v).sum())); v=rg.normal(size=len(s.B)); a=(s.dq(s.fc(None,s.B+1e-2*v))[0]-s.dq(s.fc(None,s.B-1e-2*v))[0])/2e-2; print("B gradient %.4f"%(a/(g["u_iso"]/(8*np.pi**2)*v).sum()),"%.0fs"%(time.time()-t0),flush=True)
    for c in range(nc):
        n,r=s.sites(); Fc=s.fc(); s.solvent(); s.scale(Fc); H.append(show("%d sites %.3f A"%(c+1,r),s,Fc,t0)); n,r=s.bs(); Fc=s.fc(); s.scale(Fc); H.append(show("%d B %.2f"%(c+1,r),s,Fc,t0))
    s.save(out); pickle.dump(H,open(out+".pkl","wb")); print("SAVED",out)
