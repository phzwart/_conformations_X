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

from collections import Counter
from scipy.cluster.hierarchy import fcluster,linkage
import scipy.linalg as sl
w1=pickle.load(open(HERE/"d1.6"/"all"/"waters.pkl","rb")); T=w1["T"]; d=np.r_[L["dref"],M["dref"]]; q4=1/d**2/4; n=len(H); ab=np.abs(amp)/np.where(cen,1.,2.); ph=amp/np.abs(amp); hf=H.astype(float); sh=np.r_[L["shell"],M["shell"]+NS]
# take out scale per shell, overall B, B-proportional and axial terms, which would show as density at every atom
k0=np.load(HERE/"d1.6"/"all"/"K00.npz"); zz=np.r_[pickle.load(open(DM/"k33_d0_all.pkl","rb"))["F"].z,M["ec"]]; Rl=np.asarray(L["R0"]).real[:,:3]; Nu=np.c_[np.array([(sh==s)*zz for s in range(2*NS)]).T,np.r_[Rl,hi2.nuis(M,dict(k0))]]; res0=T-Nu@np.linalg.lstsq(Nu,T,rcond=None)[0]; print("share of the pattern in scale and overall B terms",(1-(res0**2).sum(0)/(T**2).sum(0)).round(3).tolist()); T=res0
maps=[gmap(T[:,c]) for c in range(3)]; w0=np.array([waters(m) for m in maps]); sg_=[m.std() for m in maps]
NF=60; nl=np.zeros((NF,3,nW,4)); mxp=np.zeros((NF,3))
for r in range(NF):
    e=rg.choice([-1.,1.],n)
    for c in range(3): m=gmap(T[:,c]*e); nl[r,c]=waters(m); mxp[r,c]=abs(m).max()/m.std()
sd=np.sqrt((nl**2).mean(0)); s0=np.sqrt(.5*sd**2+.5*(sd**2).mean(1,keepdims=True)); z=w0/s0; zn=nl/s0; Zo=np.abs(z[:,:,0]); Zs=np.sqrt((z[:,:,1:]**2).sum(-1)); No=np.abs(zn[...,0]); Ns=np.sqrt((zn[...,1:]**2).sum(-1)); lo=np.quantile(No.max((1,2)),.95); ls=np.quantile(Ns.max((1,2)),.95); lp=np.quantile(mxp.max(1),.95); go=Zo>lo; gs_=Zs>ls
print("limits against the map's own background: gain or loss %.1f, shift %.1f, free peak %.1f sd"%(lo,ls,lp)); print("waters above the limit: gain or loss per component",go.sum(1).tolist(),"any",int(go.any(0).sum()),"| shift",gs_.sum(1).tolist(),"any",int(gs_.any(0).sum()),"| either",int((go|gs_).any(0).sum()),"of",nW)
for t in (2,3): print("  |z| above",t,"gain or loss: observed",(Zo>t).sum(1).tolist(),"background",(No>t).sum(2).mean(0).round(1).tolist())
print("mean z of gain or loss over all waters",z[:,:,0].mean(1).round(2).tolist(),"rms",np.sqrt((z[:,:,0]**2).mean(1)).round(2).tolist(),"shift rms per direction",np.sqrt((z[:,:,1:]**2).mean((1,2))).round(2).tolist())
hw=w1["hw"]; A=W["A"]; Pc,Ic,Oc=copies(X0_); tr=cKDTree(Pc); EL=np.array([a[3] for a in AT]); polar=np.isin(EL,["N","O","S"]); trp=cKDTree(Pc[polar[Ic]]); Ip=Ic[polar[Ic]]; Wc,Iw,_=copies(XW); trw=cKDTree(Wc); lab=lambda i:"%s%d %s"%(AT[i][0],AT[i][1],AT[i][2]); inb=lambda x:((x@FRC.T)-np.floor(x@FRC.T))@ORT.T
near=lambda x:(lambda r:(lab(Ip[r[1]]),float(r[0])))(trp.query(inb(x))); a_=(go|gs_).any(0); rk=np.argsort(-np.maximum(Zo/lo,Zs/ls).max(0)); rng=(A.max(0)-A.min(0))
print("waters above the limit, strongest first: gain(+)/loss(-) as fraction of a water per unit number, then over the full range of crystals")
for i in rk[:int(a_.sum())][:45]: c=int(np.maximum(Zo/lo,Zs/ls)[:,i].argmax()); print("   HOH %d B %.0f %s %.1f A | comp %d %+.3f (range %.2f) z %.1f | shift %.3f A (range %.2f) z %.1f | halves %+.3f %+.3f"%(WAT[i][1],bw[i],*near(XW[i]),c+1,w0[c,i,0],abs(w0[c,i,0])*rng[c],Zo[c,i],np.linalg.norm(w0[c,i,1:]),np.linalg.norm(w0[c,i,1:])*rng[c],Zs[c,i],hw[0,c,i,0],hw[1,c,i,0]))
print("by nearest residue",Counter(near(XW[i])[0].split()[0] for i in np.where(a_)[0]).most_common(25)); print("B of waters above the limit, median %.0f, others %.0f"%(np.median(bw[a_]),np.median(bw[~a_])))
rn=[near(x)[0].split()[0] for x in XW]; loop={"Lys102 loop A":["A%d"%i for i in range(99,108)],"Lys102 loop B":["B%d"%i for i in range(99,108)],"Ile131 loop A":["A%d"%i for i in range(127,136)],"Ile131 loop B":["B%d"%i for i in range(127,136)],"Phe156 loop A":["A%d"%i for i in range(153,160)],"Phe156 loop B":["B%d"%i for i in range(153,160)],"start A":["A%d"%i for i in range(-5,8)],"start B":["B%d"%i for i in range(-5,8)]}
for k,v in loop.items(): q=np.array([x in v for x in rn]); print("  ",k,"waters",int(q.sum()),"above the limit",int((q&a_).sum()))
SH=np.array(maps[0].shape); sites=[]
for c in range(3):
    m=maps[c]/sg_[c]; a=np.abs(m); pk=np.argwhere((a==maximum_filter(a,5,mode="wrap"))&(a>lp)); v=m[tuple(pk.T)]; f=pk/SH; done=[]
    for t in np.argsort(-abs(v)):
        im=np.array([(np.array(s.rot)/24)@f[t]+np.array(s.tran)/24 for s in GO]); dup=any((np.linalg.norm(((im-g_+.5)%1-.5)@ORT.T,axis=1)<.9).any() for g_ in done)
        if dup: continue
        done.append(f[t]); x=(f[t]%1)@ORT.T; dp,ip=tr.query(x); dw_,iw_=trw.query(x); dh,ih=trp.query(x); k="modelled water" if dw_<1.1 and dw_<dp else "protein" if dp<1.3 else "beside protein" if dp<2.3 else "empty site, bonded" if dw_>1.6 and ((2.3<=dh<=3.5) or (2.3<=dw_<=3.5)) else "beside a water" if dw_<=1.6 else "empty, no partner"; sites.append((k,c+1,float(v[t]),float(v[t]*sg_[c]),float(dp),lab(Ic[ip]),float(dw_),int(WAT[Iw[iw_]][1]),float(dh),lab(Ip[ih]),x.round(1).tolist()))
print("\nfree peaks above %.1f sd"%lp,len(sites),Counter(r[0] for r in sites)); rx=np.random.default_rng(1).random((60000,3))@ORT.T; dp=tr.query(rx)[0]; dw_=trw.query(rx)[0]; print("share of the cell: at modelled waters %.3f, protein %.3f"%(((dw_<1.1)&(dw_<dp)).mean(),(dp<1.3).mean()))
for k in ("modelled water","empty site, bonded","beside a water","beside protein","protein","empty, no partner"):
    s=[r for r in sites if r[0]==k]; print(k,len(s))
    for r in sorted(s,key=lambda r:-abs(r[2]))[:16]: print("   comp %d %+.1f sd %+.3f e/A3 | atom %.1f %s | water %.1f HOH %d | polar %.1f %s | %s"%r[1:])
# ---- how much of the pattern can waters carry? held-out reflections
def cols_(X,B,el,kinds):
    o=[]; fr=X@FRC.T; FF={e:sum(a*np.exp(-b*q4) for a,b in zip(gemmi.Element(e).it92.a,gemmi.Element(e).it92.b))+gemmi.Element(e).it92.c for e in set(el)}; base=np.array([FF[e]*np.exp(-b*q4) for e,b in zip(el,B)]).T; S=0; V=[0,0,0]; u=(np.conj(ph)/ab)[:,None]
    for R in GO:
        hR=hf@(np.array(R.rot)/24); e=base*np.exp(2j*np.pi*(hR@fr.T))*(np.exp(2j*np.pi*(hf@(np.array(R.tran)/24))))[:,None]*u; S=S+e.real; g_=hR@FRC
        for a in range(3): V[a]=V[a]-2*np.pi*g_[:,a:a+1]*e.imag
    r=([S] if "o" in kinds else [])+(V if "s" in kinds else [])+([S*q4[:,None]*10] if "b" in kinds else []); r=np.concatenate(r,1).astype(np.float32); return r/np.sqrt((r**2).mean(0))
te=rg.random(n)<.2
def cv(X):
    G=(X[~te].T@X[~te]).astype(np.float64); g_=X[~te].T@T[~te].astype(np.float32); best=None
    for l in (.03,.1,.3,1.,3.): 
        P=X[te]@sl.solve(G+l*(~te).sum()*np.eye(len(G)),g_.astype(float),assume_a="pos"); r2=1-((T[te]-P)**2).sum(0)/(T[te]**2).sum(0)
        if best is None or r2.sum()>best[0].sum(): best=(r2,l)
    return "%s (penalty %.2f, columns %d)"%(best[0].round(3).tolist(),best[1],X.shape[1])
Wm=cols_(XW,bw,["O"]*nW,"osb"); print("\nshare of the pattern predicted on held-out reflections, components 1 to 3"); print("  modelled waters, gain, shift, B",cv(Wm)); print("  modelled waters, gain only",cv(cols_(XW,bw,["O"]*nW,"o")))
bulk=rx[(dp>2.4)&(dw_>1.6)][:nW]; print("  as many made-up waters at empty places",cv(cols_(bulk,bw,["O"]*nW,"osb")))
Pm=np.concatenate([cols_(X0_[i:i+600],BAT[i:i+600],EL[i:i+600],"sb") for i in range(0,NA,600)],1); print("  protein atoms, shift and B",cv(Pm),flush=True); print("  protein and waters",cv(np.c_[Pm,Wm]),flush=True)
pickle.dump(dict(z=z,Zs=Zs,Zo=Zo,lo=lo,ls=ls,w0=w0,above=a_,sites=sites),open(HERE/"d1.6"/"all"/"waters2.pkl","wb"))
