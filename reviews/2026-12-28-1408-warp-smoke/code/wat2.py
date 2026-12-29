"""Waters in the maps of the density components (all 34 crystals, 20 to 1.6 A).
1. Every ordered water of the reference: local fit of its own density shape (gain or loss, in fractions of a water) and of its derivative (shift).
2. Free peak search, then sorting into modelled water, protein, and empty sites with a hydrogen-bond partner.
Limit for searching everything: largest value in maps made with the numbers shuffled over the crystals. Repeat: the same from two separate halves of the crystals."""
import sys; sys.path.insert(0,".")
import hi2; from hi2 import *
from scipy.ndimage import map_coordinates,spline_filter,maximum_filter
M=high(); L=prep(); W=pickle.load(open(HERE/"d1.6"/"all"/"work.pkl","rb")); A=W["A"]; rg=np.random.default_rng(0); NP=40
H=np.r_[L["hkl"],M["hkl"]].astype(np.int32); cen=np.r_[L["cen"],M["cen"]]; amp=np.r_[np.sqrt(L["eps"]*L["Sig"]),np.sqrt(M["eps"]*M["Sig"])]*np.r_[L["phase"],M["phase"]]*np.where(cen,1.,2.)
def comps(A,use=slice(None)):
    o=[]
    for r in ("low","high"): w=W[r]; th=emA(w["X"][:,use],w["Ms"][:,use],w["ob"][:,use],w["kap"],w["sh"],w["bt"][:,use].copy(),A,w["lam"].copy(),6)[0]; o.append(th[:,1:]/w["g"][:,None])
    return np.concatenate(o)
def gmap(v): return np.array(gemmi.ComplexAsuData(CELL,SG,H,(v*amp).astype(np.complex64)).transform_f_phi_to_map(sample_rate=3.5),copy=True)
def at(m,x): f=(x@FRC.T)%1; return map_coordinates(m,(f*np.array(m.shape)).T,order=3,mode="grid-wrap",prefilter=False)
# shape of a water to 1.6 A
ow=gemmi.Element("O").it92; sg=np.linspace(.05,1/1.6,400); ds=sg[1]-sg[0]; ff=sum(a*np.exp(-b*sg**2/4) for a,b in zip(ow.a,ow.b))+ow.c; rr=np.linspace(0,2,201)
def shape(B): p=(4*np.pi*sg**2*ff*np.exp(-B*sg**2/4)*np.sinc(2*rr[:,None]*sg)).sum(1)*ds; return p,np.gradient(p,rr)
bw=np.array([a[5] for a in WAT]); ocw=np.array([a[6] for a in WAT]); nW=len(WAT); g=np.stack(np.meshgrid(*[np.arange(-1.2,1.21,.3)]*3,indexing="ij"),-1).reshape(-1,3); g=g[np.linalg.norm(g,axis=1)<=1.2]; gr_=np.linalg.norm(g,axis=1); PI=[]
for i in range(nW): p,dp=shape(bw[i]); a=np.interp(gr_,rr,p); b=-np.interp(gr_,rr,dp)[:,None]*g/np.maximum(gr_,1e-6)[:,None]; PI.append(np.linalg.pinv(np.c_[a,b,np.ones(len(g))])[:4])
PI=np.array(PI); PT_=(XW[:,None]+g[None]).reshape(-1,3)
def waters(m): return np.einsum("wkp,wp->wk",PI,at(spline_filter(m,order=3,mode="grid-wrap"),PT_).reshape(nW,-1))
T=comps(A); print("components rebuilt against those of the fit, r",[round(float(np.corrcoef(T[:len(L["ec"]),c],W["low"]["T"][:,c])[0,1]),3) for c in range(3)]); maps=[gmap(T[:,c]) for c in range(3)]; w0=np.array([waters(m) for m in maps]); sdm=[];
hv=np.array_split(rg.permutation(N),2); HM=[]; hw=[]
for h in hv: Th=comps(A[h]-A[h].mean(0),h); hm=[gmap(Th[:,c]) for c in range(3)]; HM.append(hm); hw.append([waters(m) for m in hm])
hw=np.array(hw); nl=[]; mx=[]; vs=[np.zeros(maps[0].shape) for _ in range(3)]
for q in range(NP):
    Tp=comps(A[rg.permutation(N)]); mp=[gmap(Tp[:,c]) for c in range(3)]; nl.append([waters(m) for m in mp]); mx.append([m.std() for m in mp]); mx[-1]+=[abs(m).max()/m.std() for m in mp]
    if q%10==9: print("shuffle",q+1,flush=True)
nl=np.array(nl); mx=np.array(mx)
print("map sd: components",[round(float(m.std()),4) for m in maps],"shuffled",mx[:,:3].mean(0).round(4).tolist(),"e/A3 per unit of crystal number")
# ---- 1. waters of the model
sd=np.sqrt((nl**2).mean(0)); s0=np.sqrt((sd**2).mean(1,keepdims=True)*.3+.7*sd**2); z=w0/s0; zn=nl/s0[None]; amp_o=w0[:,:,0]; Zo=np.abs(z[:,:,0]); Zs=np.sqrt((z[:,:,1:]**2).sum(-1)); No=np.abs(zn[:,:,:,0]); Ns=np.sqrt((zn[:,:,:,1:]**2).sum(-1)); lo=np.quantile(No.max((1,2)),.95); ls=np.quantile(Ns.max((1,2)),.95)
print("\nwaters",nW,"| limit for searching all waters and components: gain or loss %.1f, shift %.1f"%(lo,ls)); go=Zo>lo; gs_=Zs>ls
print("waters with gain or loss above the limit, per component",go.sum(1).tolist(),"any",int(go.any(0).sum()),"| shift",gs_.sum(1).tolist(),"any",int(gs_.any(0).sum()),"| either",int((go|gs_).any(0).sum()))
for t in (2,3): print("  above %d sd, gain or loss: observed"%t,(Zo>t).sum(1).tolist(),"shuffled mean",(No>t).sum(2).mean(0).round(1).tolist())
print("two halves of the crystals, r over all waters: gain or loss",[round(float(np.corrcoef(hw[0,c,:,0],hw[1,c,:,0])[0,1]),2) for c in range(3)],"shift",[round(float(np.corrcoef(hw[0,c,:,1:].ravel(),hw[1,c,:,1:].ravel())[0,1]),2) for c in range(3)],"| same sign in both halves among those above the limit",[f"{int((np.sign(hw[0,c,go[c],0])==np.sign(hw[1,c,go[c],0])).sum())}/{int(go[c].sum())}" for c in range(3)])
print("size of the gain or loss per unit of the crystal number, above the limit: median %.3f largest %.3f of a full water; over all waters rms"%(np.median(np.abs(amp_o)[go]),np.abs(amp_o)[go].max()),np.sqrt((amp_o**2).mean(1)).round(3).tolist(),"shuffled",np.sqrt((nl[:,:,:,0]**2).mean((0,2))).round(3).tolist())
Pc,Ic,Oc=copies(X0_); tr=cKDTree(Pc); EL=np.array([a[3] for a in AT]); polar=np.isin(EL,["N","O","S"]); trp=cKDTree(Pc[polar[Ic]]); Ip=Ic[polar[Ic]]; Wc,Iw,_=copies(XW); trw=cKDTree(Wc)
lab=lambda i:"%s%d %s"%(AT[i][0],AT[i][1],AT[i][2]); inb=lambda x:((x@FRC.T)-np.floor(x@FRC.T))@ORT.T
def near(x): d,j=trp.query(inb(x)); return lab(Ip[j]),round(float(d),1)
ord_=np.argsort(-np.maximum(Zo/lo,Zs/ls).max(0))
print("strongest waters: number, B, occupancy, nearest polar atom, component, gain(+) or loss(-) as fraction, z, z of shift, halves")
for i in ord_[:30]:
    c=int(np.maximum(Zo/lo,Zs/ls)[:,i].argmax()); print("   HOH %d B %.0f q %.2f  %s %.1f A | comp %d  %+.3f z %.1f | shift %.3f A z %.1f | halves %+.3f %+.3f"%(WAT[i][1],bw[i],ocw[i],*near(XW[i]),c+1,amp_o[c,i],Zo[c,i],np.linalg.norm(w0[c,i,1:]),Zs[c,i],hw[0,c,i,0],hw[1,c,i,0]))
# does it follow B, and which are quiet
a_=(go|gs_).any(0); print("B of waters above the limit, median %.0f; the others %.0f"%(np.median(bw[a_]),np.median(bw[~a_])),"| distance to nearest polar protein atom, median",round(float(np.median([near(x)[1] for x in XW[a_]])),1) if a_.any() else None,round(float(np.median([near(x)[1] for x in XW[~a_]])),1))
from collections import Counter
print("above the limit by nearest residue",Counter(near(XW[i])[0].split()[0] for i in np.where(a_)[0]).most_common(20))
# ---- 2. free search
lim=[float(np.quantile(mx[:,3:].max(1),.95))]*3; sdn=mx[:,:3].mean(0); SH=np.array(maps[0].shape); rows=[]
for c in range(3):
    m=maps[c]; a=np.abs(m); pk=np.argwhere((a==maximum_filter(a,5,mode="wrap"))&(a>lim[c]*sdn[c])); x=(pk/SH)@ORT.T
    # one of each set of symmetry copies
    f=pk/SH; key=[]
    for p in f: q=np.array([((np.array(s.rot)/24)@p+np.array(s.tran)/24)%1 for s in GO]).round(2)%1; key.append(tuple(min(map(tuple,q.tolist()))))
    _,ui=np.unique([str(k) for k in key],return_index=True); x=x[ui]; pk=pk[ui]; dp,ip=tr.query(x); dw,iw_=trw.query(x); dh,ih=trp.query(x); hh=[at(spline_filter(HM[s][c],order=3,mode="grid-wrap"),x)/HM[s][c].std() for s in (0,1)]
    for t in range(len(x)): k="protein" if dp[t]<1.1 else "modelled water" if dw[t]<1.1 else "empty, bonded" if dp[t]>=2.2 and (dh[t]<3.5 or 2.2<dw[t]<3.5) else "near protein" if dp[t]<2.2 else "other"; rows.append((k,c+1,float(m[tuple(pk[t])]/sdn[c]),float(m[tuple(pk[t])]),float(dp[t]),lab(Ic[ip[t]]),float(dw[t]),int(WAT[Iw[iw_[t]]][1]),float(dh[t]),lab(Ip[ih[t]]),float(hh[0][t]),float(hh[1][t]),x[t].round(2).tolist()))
print("\nfree search: limit %.1f sd of a shuffled map; peaks"%lim[0],Counter((r[1],r[0]) for r in rows),"| asymmetric unit by volume: within 1.1 A of a water %.2f, of protein %.2f"%tuple(float((t_.query(np.random.default_rng(1).random((40000,3))@ORT.T)[0]<1.1).mean()) for t_ in (trw,tr)))
for k in ("modelled water","empty, bonded","near protein","other","protein"):
    s=sorted([r for r in rows if r[0]==k],key=lambda r:-abs(r[2])); print(k,len(s),"positive",sum(r[2]>0 for r in s),"| same sign in both halves",sum(np.sign(r[10])==np.sign(r[2])==np.sign(r[11]) for r in s))
    for r in s[:14]: print("   comp %d %+.1f sd %+.3f e/A3 | protein %.1f %s | water %.1f HOH %d | polar %.1f %s | halves %+.1f %+.1f | %s"%r[1:-1].__add__((r[-1],)))
pickle.dump(dict(w0=w0,z=z,Zs=Zs,lo=lo,ls=ls,hw=hw,rows=rows,T=T),open(HERE/"d1.6"/"all"/"waters.pkl","wb"))
