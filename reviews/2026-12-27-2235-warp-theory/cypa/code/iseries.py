"""CypA warm crystals through phridge's own intensity-likelihood series (read-only use of the repo)."""
import sys,os,pickle,json,time,types
sys.dont_write_bytecode=True
PH="/home/claude/phzwart/phridge"; sys.path.insert(0,PH+"/src")
import numpy as np,gemmi,re
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE/"iser"; (OUT/"stage1").mkdir(parents=True,exist_ok=True)
A0,B0,dat=pickle.load(open(HERE/"series_input.pkl","rb"))
WT6=["3K0N","5F66","5KUZ","6U5C","6U5D","6U5E"]; MUT=["6BTA","5WC7"]; DOSE=["5KV%d"%i for i in range(8)]
DMIN,DMAX,NSH=1.70,20.0,10
SG=gemmi.SpaceGroup("P 21 21 21"); GO=SG.operations()
def fcalc(p,atoms,dmin=DMIN,mask=True):
    d=dat[p]; cell=gemmi.UnitCell(*d["cell"]); R,pc,q=d["place"]; st=gemmi.Structure(); st.cell=cell; st.spacegroup_hm="P 21 21 21"; mo=gemmi.Model(1); ch=gemmi.Chain("A"); cur=None
    for a in atoms:
        if cur is None or cur.seqid.num!=a[0]:
            if cur is not None: ch.add_residue(cur)
            cur=gemmi.Residue(); cur.name=a[1]; cur.seqid=gemmi.SeqId(a[0]," ")
        at=gemmi.Atom(); at.name=a[2]; at.element=gemmi.Element(a[3]); at.pos=gemmi.Position(*((a[4]-pc)@R+q)); at.b_iso=a[5]; at.occ=1; cur.add_atom(at)
    ch.add_residue(cur); mo.add_chain(ch); st.add_model(mo); st.setup_entities()
    dc=gemmi.DensityCalculatorX(); dc.d_min=dmin-.02; dc.rate=2; dc.set_grid_cell_and_spacegroup(st); dc.put_model_density_on_grid(st[0]); fc=gemmi.transform_map_to_f_phi(dc.grid).prepare_asu_data(dmin=dmin-.01)
    out=[dict(zip(map(tuple,fc.miller_array.tolist()),fc.value_array))]
    if mask:
        g=gemmi.FloatGrid(); g.setup_from(st,spacing=.45); gemmi.SolventMasker(gemmi.AtomicRadiiSet.Cctbx).put_mask_on_float_grid(g,st[0]); fm=gemmi.transform_map_to_f_phi(g).prepare_asu_data(dmin=dmin-.01); out.append(dict(zip(map(tuple,fm.miller_array.tolist()),fm.value_array)))
    return out
def intensities(p):
    bk=gemmi.cif.read(str(HERE/"sf"/(p+".cif")))[0]; num=lambda t:np.array([gemmi.cif.as_number(x) for x in bk.find_loop("_refln."+t)]); h=np.array([[int(x) for x in bk.find_loop("_refln.index_"+k)] for k in "hkl"]).T
    I,s=num("intensity_meas"),num("intensity_sigma"); cell=gemmi.UnitCell(*dat[p]["cell"]); m=gemmi.Mtz(with_base=True); m.spacegroup=SG; m.set_cell_for_all(cell); m.add_dataset("d"); m.add_column("I","J"); m.add_column("S","Q"); m.set_data(np.c_[h,I,s].astype(np.float32)); m.ensure_asu(); a=np.array(m.array); h,I,s=a[:,:3].astype(int),a[:,3].astype(float),a[:,4].astype(float); d=1/np.sqrt([cell.calculate_1_d2(x) for x in h.tolist()])
    k=np.isfinite(I)&np.isfinite(s)&(s>0)&(d>=DMIN)&(d<=DMAX)&~np.array([GO.is_systematically_absent(x) for x in h.tolist()]); h,I,s,d=h[k],I[k],s[k],d[k]; _,u=np.unique(h,axis=0,return_index=True); return h[u],I[u],s[u],d[u],len(h)-len(u)
def stage1(p):
    dest=OUT/"stage1"/(p+".npz")
    if dest.exists(): return
    from phridge.contrib.intensity_ll.ground_state import fit_crystal_nuisance
    from phridge.contrib.intensity_ll.stein import equal_count_shells
    t0=time.time(); h,I,sI,d,dup=intensities(p); fc,fm=fcalc(p,A0); ok=np.array([tuple(x) in fc for x in h.tolist()]); h,I,sI,d=h[ok],I[ok],sI[ok],d[ok]; T=[tuple(x) for x in h.tolist()]
    fc=np.array([fc[x] for x in T],complex); fm=np.array([fm[x] for x in T],complex); cell=gemmi.UnitCell(*dat[p]["cell"]); s_cart=h@np.array(cell.frac.mat.tolist()); eps=np.array([GO.epsilon_factor(x) for x in h.tolist()],float); cen=np.array([GO.is_reflection_centric(x) for x in h.tolist()])
    shell=equal_count_shells(1/d**2,NSH); sw=np.array([np.mean(I[shell==k]/eps[shell==k]) for k in range(NSH)])[shell]; rot=np.array([np.diag(x) for x in((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))],float)
    r=fit_crystal_nuisance(I,sI,eps,cen,s_cart,fc,fm,np.ones(len(I),bool),shell,NSH,rot,sw)
    np.savez_compressed(dest,hkl=h,d=d,I=I,sI=sI,eps=eps,cen=cen,s_cart=s_cart,fc=fc,fmask=fm,sw=sw,shell=shell,G=r["G"],k=r["k"],b_cart=r["b_cart"],k_sol=r["k_sol"],b_sol=r["b_sol"],sigma_a_shell=r["sigma_a_shell"],D_shell=r["D_shell"],nll=r["nll_work_mean"],cell=np.array(dat[p]["cell"]))
    print(p,"n",len(I),"dup",dup,"neg",int((I<0).sum()),"cell",np.round(dat[p]["cell"][:3],2),"k_sol %.2f B_sol %.0f Biso %.1f"%(r["k_sol"],r["b_sol"],r["b_iso"]),"sigmaA",np.round(r["sigma_a_shell"],2).tolist(),"%.0fs"%(time.time()-t0),flush=True)
# phridge's own normalisation, taken verbatim from the Mac1 driver (its module needs cctbx only at import)
src=open(PH+"/examples/datasets/mac1_ground_state.py").read(); fn=re.search(r"def build_matrix.*?(?=\ndef )",src,re.S).group(0); exec(fn)
def matrix(ids,em=12):
    from phridge.contrib.intensity_ll.ground_state import GroundStateOptions,fit_joint
    M=build_matrix(ids,NSH,0.8); f=OUT/("joint_%s.npz"%"-".join(ids)[:60])
    if f.exists(): z=np.load(f); 
    else:
        g=fit_joint(M["Zo"],M["sZ"],M["obs"],M["ec"],M["cen"],M["shell"],NSH,M["sa1"],GroundStateOptions(em_iterations=em,rho_grid=11,sigma_g_grid=13,n_scan=40,n_fine=32),verbose=False); np.savez(f,sigma_g=g["sigma_g"],rho=g["rho"],ll=g["loglik_history"]); z=np.load(f)
    M["sigma_g"],M["rho"]=z["sigma_g"],z["rho"]; return M
def fit(M,K,mask=None,cols=None,no=4):
    from phridge.contrib.intensity_ll.low_rank_series import SeriesOptions,fit_series
    c=slice(None) if cols is None else cols
    return fit_series(M["Zo"][:,c],M["sZ"][:,c],M["obs"][:,c],M["cen"],M["shell"],M["ec"],M["sigma_g"],np.minimum(M["rho"],.99)[:,c],K,mask=mask,options=SeriesOptions(n_outer=no,n_inner=3,free_scale=True))
def heldout(M,Ks,folds=2):
    from phridge.contrib.intensity_ll.low_rank_series import heldout_loglik
    R={}
    for K in Ks:
        v=[]
        for f in range(folds):
            rng=np.random.default_rng(1000+f); held=(rng.random(M["obs"].shape)<.1)&M["obs"]; held[(M["obs"]&~held).sum(1)==0]=False; F=fit(M,K,mask=~held,no=3); ll=heldout_loglik(F,M["Zo"],M["sZ"],M["obs"],M["cen"],M["shell"],held); h,n=np.nonzero(held&M["obs"]); v.append((ll.mean(),[ll[n==j].mean() for j in range(M["obs"].shape[1])]))
        R[K]=(np.mean([x[0] for x in v]),np.mean([x[1] for x in v],0)); print("  K",K,"held-out log L per cell %.4f"%R[K][0],"gain %.4f"%(R[K][0]-R[Ks[0]][0]),"per crystal",np.round(R[K][1]-R[Ks[0]][1],3).tolist(),flush=True)
    return R
if __name__=="__main__":
    for p in WT6+MUT+DOSE: stage1(p)
    res={}
    for lab,ids,Ks in(("WT6",WT6,[0,1,2,3,4]),("WT6+MUT",WT6+MUT,[0,1,2,3,4]),("WT14",WT6+DOSE,[0,1,2,3,4,5])):
        M=matrix(ids); print("==",lab,"reflections",len(M["ec"]),"sigma_g",np.round(M["sigma_g"],3).tolist(),flush=True); res[lab]=heldout(M,Ks); pickle.dump(res,open(OUT/"heldout.pkl","wb"))
    print("DONE")
