"""One new crystal against the frozen series of the 32 DMSO crystals. Nothing of the series is refitted.
Fields, common structure and density components are those of the 32; the new crystal gets its own scale, B, solvent, 31 numbers (movement, B) and, in the last stage, 3 density numbers.
Output: difference map to 1.6 A at each stage, peaks found without looking at the ligand, then occupancy of the authors' ligand pose in the map."""
import sys; sys.path.insert(0,".")
import c32,mac,json; from c32 import *
from scipy.ndimage import map_coordinates,maximum_filter
LO=HERE/"lowocc"; F=FA_; vf=np.where(F.isr,.1**2,0.); vf[~F.isr]=F.vs; L=prep(); L["U"]=L["U"]*0; M=hi2.high(); NB=["scale","rigid","movement","density"]
nd=fields(0)[0].shape[1]
src=open("d32.py").read(); exec(src[src.index("def resid("):src.index("def allres(")])
def fit(X,n,G,K,upto):
    v=np.r_[vf[:24],np.ones(3),vf[24],np.ones(3)]*(np.arange(31)<upto); _,Cs=coef(L,G,n,X,np.diag(v),K,np.zeros(len(X),complex)); c=np.zeros(31); c[v>0]=Cs[0][0]; return c,Cs[0][1],Cs[0][2]
def base():
    f=LO/"base.pkl"
    if f.exists(): return pickle.load(open(f,"rb"))
    labs,J=setup(0); P={}
    for n in range(34): Jn=J.pop(n); P[n]=np.concatenate([Jn[:,F.fx[:24]],Jn[:,F.wi]@F.V[0].astype(np.float32),Jn[:,F.fx[24:25]],Jn[:,F.bi]@F.V[1].astype(np.float32)],1)
    CO={n:fit(P[n],n,F.snap,0,31) for n in range(34)}; CD={n:fit(P[n],n,F,3,31) for n in range(34)}; b0={n:fit(P[n],n,F.snap,0,0)[2] for n in range(34)}
    ks=[dict(np.load(DA/("K%02d.npz"%n))) for n in range(34)]; offs=[sum(pred(ks[n],CO[n][0],0,F,0)) for n in K32]; A_=np.array([CD[n][1] for n in K32]); G1=train(M,ks,K32,offs,A_-A_.mean(0)); o=dict(P=P,CO=CO,CD=CD,b0=b0,z=G1.z,T=G1.T,cov=G1.cov,gsc=G1.gsc); pickle.dump(o,open(f,"wb"),protocol=4); return o
def addcol(m,z):
    """normalised intensities of a new crystal on the scale of the series"""
    ix={tuple(h):i for i,h in enumerate(z["hkl"].tolist())}; q=np.array([ix.get(tuple(h),-1) for h in m["hkl"].tolist()]); k=q>=0; den=m["eps"]*m["Sig"]*float(z["G"])**2 if np.ndim(z["G"])==0 else m["eps"]*m["Sig"]; Zn=np.zeros(len(q)); sn=np.ones(len(q)); G=z["G"] if np.ndim(z["G"]) else np.full(len(z["I"]),float(z["G"])); Zn[k]=(z["I"]/G**2)[q[k]]/(m["eps"]*m["Sig"])[k]; sn[k]=np.maximum((z["sI"]/G**2)[q[k]]/(m["eps"]*m["Sig"])[k],1e-6)
    m["Zo"]=np.c_[m["Zo"][:,:34],Zn]; m["sZ"]=np.c_[m["sZ"][:,:34],sn]; m["obs"]=np.c_[m["obs"][:,:34],k]; return k.mean()
def reindex(d,p):
    """P43 leaves h,k,l and k,h,-l open: pick the setting of the series"""
    m=gemmi.read_mtz_file(str(p)); m.ensure_asu(); a=np.array(m.array); i=[k for k,l in enumerate(m.column_labels()) if l.startswith("IMEAN")][0]; D={tuple(h):v for h,v in zip(a[:,:3].astype(int).tolist(),a[:,i])}; asu=gemmi.ReciprocalAsu(SG); H=L["hkl"][::3].tolist(); r=np.log(np.maximum(L["Zo"][:,K32].mean(1)[::3]*1.,1e-3)); o=[]
    for f in (lambda h:h,lambda h:[h[1],h[0],-h[2]]):
        v=np.array([D.get(tuple(asu.to_asu(f(h),GO)[0]),np.nan) for h in H]); q=np.isfinite(v); s=L["shell"][::3][q]; x=v[q]/np.array([v[q][s==t].mean() for t in range(NS)])[s]; o.append(np.corrcoef(np.log(np.maximum(x,1e-2)),r[q])[0,1])
    return o
def new(d,DATA_):
    mac.DATA=DATA_; n=34; IDS[34:]=[d]; X={}
    for lab,dm,m in (("lo",2.5,L),("hi",1.6,M)):
        o=LO/lab; (o/"stage1").mkdir(parents=True,exist_ok=True); mac.OUT=o; mac.DMIN=dm; mac.stage1(d); print("   ",lab,"share of the reflections of the series that were measured %.3f"%addcol(m,np.load(o/"stage1"/(d+".npz"))))
        hi2.DH=o/d; (hi2.DH/"stage1").mkdir(parents=True,exist_ok=True); s=hi2.DH/"stage1"/(d+".npz"); s.exists() or os.symlink(o/"stage1"/(d+".npz"),s); hi2.high=lambda m=m:m; hi2.cols(34); X[lab]=dict(np.load(hi2.DH/"K34.npz"))
    mac.OUT=HERE/"d2.5"; mac.DMIN=2.5; z=np.load(LO/"lo"/"stage1"/(d+".npz")); q=1/L["dref"]**2/4; u=np.conj(L["phase"])/np.sqrt(L["eps"]*L["Sig"]); Y=np.load(DM/"Q0.npy"); Y=(np.c_[Y[:,F.fx[:24]],Y[:,F.wi]@F.V[0].astype(np.float32)]*u[:,None]).real; s=float(z["k_sol"])*np.exp(-(float(z["b_sol"])-BS)*q); k=X["lo"]; return np.c_[k["K"]+s[:,None]*Y,k["S"]].astype(np.float32),X["hi"]
H=np.r_[L["hkl"],M["hkl"]].astype(np.int32); Hf=H.astype(float); cen=np.r_[L["cen"],M["cen"]]; fs=np.r_[np.sqrt(L["eps"]*L["Sig"]),np.sqrt(M["eps"]*M["Sig"])]; ph=np.r_[L["phase"],M["phase"]]; q4=1/np.r_[L["dref"],M["dref"]]**2/4; sh=np.r_[L["shell"],M["shell"]+NS]
def gm(v,sr=3.): return np.array(gemmi.ComplexAsuData(CELL,SG,H,(v*np.where(cen,1.,2.)*fs*ph).astype(np.complex64)).transform_f_phi_to_map(sample_rate=sr),copy=True)
def at(m,x): return map_coordinates(m,(((x@FRC.T)%1)*np.array(m.shape)).T,order=1,mode="grid-wrap")
def residuals(B,n,Xn,kh):
    fits={"scale":fit(Xn,n,F.snap,0,0),"rigid":fit(Xn,n,F.snap,0,24),"movement":fit(Xn,n,F.snap,0,31),"density":fit(Xn,n,F,3,31)}; R={}
    for s,(c,a,_) in fits.items():
        a=a if s=="density" else np.zeros(3); src_=F if s=="density" else F.snap; rl=resid(L,src_.z+(F.T@a if s=="density" else 0),src_.cov[:,0,0],src_.gsc,np.asarray(L["R0"]).real,Xn@c,n)/src_.gsc; rh=resid(M,B["z"]+B["T"]@a,B["cov"][:,0,0],B["gsc"],nuis(M,kh),sum(pred(kh,c,0,F,0)),n)/B["gsc"]; R[s]=np.r_[rl,rh]
    return fits,R
FFc={}
def form(e):
    if e not in FFc: c=gemmi.Element(e).it92; FFc[e]=sum(a*np.exp(-b*q4) for a,b in zip(c.a,c.b))+c.c
    return FFc[e]
def column(el,x,B):
    fr=x@FRC.T; o=0; B=np.broadcast_to(B,len(el))
    for g in GO: hR=Hf@(np.array(g.rot)/24); o=o+sum(form(e)*np.exp(-b*q4)*np.exp(2j*np.pi*(hR@f)) for e,f,b in zip(el,fr,B))*np.exp(2j*np.pi*(Hf@(np.array(g.tran)/24)))
    return (o*np.conj(ph)/fs).real
Pc,Ic,_=copies(X0_); trp=cKDTree(Pc); Wc,Iw,_=copies(XW); trw=cKDTree(Wc)
inb=lambda x:((x@FRC.T)-np.floor(x@FRC.T))@ORT.T
def peaks(v,rg,top=12):
    m=gm(v); s=m.std(); lim=np.quantile([abs(y).max()/y.std() for y in (gm(v*rg.choice([-1.,1.],len(v))) for _ in range(20))],.95); a=m/s; pk=np.argwhere((abs(a)==maximum_filter(abs(a),5,mode="wrap"))&(abs(a)>4)); val=a[tuple(pk.T)]; o=[];done=[]
    for t in np.argsort(-abs(val)):
        f=pk[t]/np.array(m.shape); im=np.array([(np.array(g.rot)/24)@f+np.array(g.tran)/24 for g in GO])
        if any((np.linalg.norm(((im-h+.5)%1-.5)@ORT.T,axis=1)<.9).any() for h in done): continue
        done.append(f); x=f@ORT.T; d_,i_=trp.query(x); dw,iw=trw.query(x); o.append((x,float(val[t]),"%s%d %s"%(AT[Ic[i_]][0],AT[Ic[i_]][1],AT[Ic[i_]][2]),float(d_),float(dw),int(WAT[Iw[iw]][1])))
        if len(o)>=60: break
    return lim,o
def ligand(d):
    """authors' pose, moved into the frame of the series on the molecule that holds it"""
    s=gemmi.read_structure(str(LO/d/"ligand.pdb")); aa=lambda r:gemmi.find_tabulated_residue(r.name).is_amino_acid(); ref={(a[0],a[1]):a[4] for a in AT if a[2]=="CA"}; out=[]
    for ch in s[0]:
        for r in ch:
            hv=[a for a in r if a.element.name not in ("H","D")]
            if aa(r) or r.name=="HOH" or len(hv)<5: continue
            x=np.array([a.pos.tolist() for a in hv]); best=min((np.linalg.norm(np.array(r2["CA"][0].pos.tolist())-x.mean(0)),c.name) for c in s[0] for r2 in c if aa(r2) and r2.find_atom("CA","*"))[1]; ca={(c.name,q.seqid.num):np.array(q["CA"][0].pos.tolist()) for c in s[0] for q in c if c.name==best and aa(q) and q.find_atom("CA","*")}; k=[q for q in ca if q in ref and q[1]>6]; X=np.array([ca[q] for q in k]); Y=np.array([ref[q] for q in k]); mx,my=X.mean(0),Y.mean(0); u,_,v=np.linalg.svd((X-mx).T@(Y-my)); S=np.diag([1,1,np.sign(np.linalg.det(u@v))]); rot=(u@S@v).T; out.append(dict(name=r.name,ch=best,el=[a.element.name for a in hv],an=[a.name for a in hv],x=(x-mx)@rot.T+my,B=np.array([a.b_iso for a in hv]),occ=float(np.mean([a.occ for a in hv])),fit=float(np.sqrt((((X-mx)@rot.T+my-Y)**2).sum(1).mean()))))
    return out
