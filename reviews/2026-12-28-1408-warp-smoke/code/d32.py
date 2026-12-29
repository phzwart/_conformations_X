"""P0102 and P0113 against the series of the other 32: fields and model frozen, numbers refined, then difference maps to 1.6 A. The same maps of the 32 are the reference."""
import sys; sys.path.insert(0,".")
import c32; from c32 import *
from collections import Counter
from scipy.ndimage import map_coordinates,maximum_filter
F=FA_; lab=P_["lab"]; rg=np.random.default_rng(0); nm=[i[-4:] for i in IDS]
# ---------- 1. scores: the two, against left-out crystals of the 32
E={}; [E.update(pickle.load(open(D32/("k33_d0_%d.pkl"%k),"rb"))["E"]) for k in range(6)]; E2=P_["E"]; Eold={}; [Eold.update(pickle.load(open(DM/("k33_d0_%d.pkl"%k),"rb"))["E"]) for k in range(6)]
pr_=(("rigid","scale and B"),("stretch","rigid"),("warp 1","stretch"),("warp 2","warp 1"),("warp 3","warp 2"),("molecule B","warp 3"),("B field 3","molecule B"),("B field 3","scale and B"),("density 3","no density, last fit"),("density 3","B field 3"),("density 3","scale and B"))
print("gain per reflection to 2.5 A: 32 crystals left out of their own fit | the two, fields of the 32 frozen | the same 32 in the old series")
for a,b in pr_: v=np.array([E[n][a]-E[n][b] for n in K32]); o=np.array([Eold[n][a]-Eold[n][b] for n in K32]); print("  %-10s over %-22s mean %.4f median %.4f improved %d/32 largest %.4f | %s | old mean %.4f"%(a,b,v.mean(),np.median(v),(v>0).sum(),v.max(),[round(float(E2[n][a]-E2[n][b]),4) for n in TWO],o.mean()))
v=np.array([E[n]["density 3"]-Eold[n]["density 3"] for n in K32]); print("  the 32, full model, new series against old, mean %.4f better %d/32"%(v.mean(),(v>0).sum())); v=np.array([E[n]["B field 3"]-Eold[n]["B field 3"] for n in K32]); print("  movement and B only, new against old, mean %.4f better %d/32"%(v.mean(),(v>0).sum()))
print("density variance, series of 32: %.2e, old series %.2e"%(F.lam.sum(1).mean(),pickle.load(open(DM/"k33_d0_all.pkl","rb"))["F"].lam.sum(1).mean()))
Fo=pickle.load(open(DM/"k33_d0_all.pkl","rb"))["F"]; q_=lambda X:np.linalg.qr(X)[0]
for a,j in (("warp",0),("B",1)): print("fields of the new series inside the old one,",a,np.linalg.svd(q_(F.V[j]).T@q_(Fo.V[j]),compute_uv=False).round(3).tolist(),"sizes new",np.sqrt((F.V[j]**2).sum(0)).round(4).tolist(),"old",np.sqrt((Fo.V[j]**2).sum(0)).round(4).tolist())
# ---------- 2. numbers with everything else frozen
L=prep(); L["U"]=L["U"]*0; labs,J=setup(0); M=hi2.high(); ks=[dict(np.load(DA/("K%02d.npz"%n))) for n in range(N)]; vf=np.where(F.isr,.1**2,0.); vf[~F.isr]=F.vs
def go(n,G=None,K=0,upto=31):
    G=F.snap if G is None else G; Jn=J[n]; X=np.concatenate([Jn[:,F.fx[:24]],Jn[:,F.wi]@F.V[0].astype(np.float32),Jn[:,F.fx[24:25]],Jn[:,F.bi]@F.V[1].astype(np.float32)],1); v=np.r_[vf[:24],np.ones(3),vf[24],np.ones(3)]*(np.arange(31)<upto); _,Cs=coef(L,G,n,X,np.diag(v),K,np.zeros(len(X),complex)); c=np.zeros(31); c[v>0]=Cs[0][0]; return c,Cs[0][1],Cs[0][2]
CO={n:go(n) for n in range(N)}; CD={n:go(n,F,3) for n in range(N)}
A32=np.array([np.r_[CD[n][0][24:27],CD[n][0][28:31],CD[n][1]] for n in K32]); s32=A32.std(0); A2=np.array([np.r_[CD[n][0][24:27],CD[n][0][28:31],CD[n][1]] for n in TWO]); print("\nnumbers of the two in units of the spread of the 32 (warp 1-3, B 1-3, density 1-3)"); [print("  P%s"%nm[n],(A2[j]/s32).round(1).tolist()) for j,n in enumerate(TWO)]; print("   largest among the 32",(np.abs(A32)/s32).max(0).round(1).tolist())
rs=np.array([CD[n][0][:24] for n in range(N)]); s=rs[K32].std(0); print("   rigid motion and stretch, largest in units of the 32:",[(nm[n],round(float((np.abs(rs[n]-rs[K32].mean(0))/s).max()),1)) for n in TWO])
b0={n:go(n,None,0,0)[2] for n in range(N)}; shr=lambda d,n:1-d[n][2].mean()/b0[n].mean(); print("share of the difference from the common structure explained to 2.5 A: movement and B, 32 median %.2f, the two %s | with density, 32 median %.2f, the two %s"%(np.median([shr(CO,n) for n in K32]),[round(float(shr(CO,n)),2) for n in TWO],np.median([shr(CD,n) for n in K32]),[round(float(shr(CD,n)),2) for n in TWO]))
print("what remains, typical difference in amplitude, per cent: 32 median %.2f, the two %s"%(100*np.median([np.sqrt(.5*CD[n][2].mean()) for n in K32]),[round(float(100*np.sqrt(.5*CD[n][2].mean())),2) for n in TWO]))
# ---------- 3. difference amplitudes to 1.6 A
tr=K32; c_tr=np.array([CO[n][0] for n in tr]); offs=[sum(pred(ks[n],CO[n][0],0,F,0)) for n in tr]; AT_=np.array([CD[n][1] for n in tr]); G1=train(M,ks,tr,offs,AT_-AT_.mean(0)); G0=Box(z=G1.z,T=G1.T,cov=G1.cov,gsc=G1.gsc); sL=L["shell"]
def resid(m,z,cv,gs,R,off,n):
    sh=m["shell"]; ob=m["obs"][:,n]; XX=lam_xx(m); D=np.ones(NS); be=np.full(NS,.004); c0=np.zeros(R.shape[1])
    for _ in range(6): y,w=newton(m,m["Zo"][:,n],m["sZ"][:,n],z,D[sh],be[sh],(off+R@c0)*gs+0j); w=np.where(ob,1/(1/w+cv),0); Bn=np.c_[XX*z[:,None],R*gs[:,None]]; q=np.linalg.solve((Bn*w[:,None]).T@Bn+1e-6*np.eye(Bn.shape[1]),(Bn*w[:,None]).T@y); D*=1+np.clip(q[:NS],-.3,.3); c0+=q[NS:]
    E_=np.sqrt(np.maximum(m["Zo"][:,n],0)); e=.5*m["sZ"][:,n]/np.maximum(E_,.15); y,_=newton(m,m["Zo"][:,n],m["sZ"][:,n],z,D[sh],be[sh],(off+R@c0)*gs+0j); return np.where(ob,y,0)/(1+e**2/.03**2)
def allres(stage):
    o=[]
    for n in range(N):
        c=(CD if stage=="density" else CO)[n][0].copy(); a=CD[n][1]*(stage=="density")
        if stage=="rigid": c=np.r_[go(n,None,0,24)[0]]
        ol=J[n][:,F.fx[:24]]@c[:24]+J[n][:,F.wi]@(F.V[0]@c[24:27])+J[n][:,F.fx[24]]*c[27]+J[n][:,F.bi]@(F.V[1]@c[28:31]); oh=sum(pred(ks[n],c,0,F,0)); src=F if stage=="density" else F.snap
        rl=resid(L,src.z+(F.T@a if stage=="density" else 0),src.cov[:,0,0],src.gsc,np.asarray(L["R0"]).real,ol,n)/src.gsc; rh=resid(M,G1.z+(G1.T@a),G1.cov[:,0,0],G1.gsc,nuis(M,ks[n]),oh,n)/G1.gsc; o.append(np.r_[rl,rh])
    return np.array(o).T
R_={s:allres(s) for s in ("rigid","movement","density")}
H=np.r_[L["hkl"],M["hkl"]].astype(np.int32); cen=np.r_[L["cen"],M["cen"]]; fs=np.r_[np.sqrt(L["eps"]*L["Sig"]),np.sqrt(M["eps"]*M["Sig"])]; ph=np.r_[L["phase"],M["phase"]]; dbl=np.where(cen,1.,2.); d=np.r_[L["dref"],M["dref"]]
def gm(v): return np.array(gemmi.ComplexAsuData(CELL,SG,H,(v*dbl*fs*ph).astype(np.complex64)).transform_f_phi_to_map(sample_rate=3.),copy=True)
def at(m,x): return map_coordinates(m,(((x@FRC.T)%1)*np.array(m.shape)).T,order=1,mode="grid-wrap")
W=fs*np.sqrt(dbl); print("\nsize of the difference maps to 1.6 A (rms, relative to the median of the 32) and r between the two")
for s,X in R_.items(): X=X*W[:,None]; p=np.sqrt((X**2).mean(0)); r=np.corrcoef(X.T); iu=[(i,j) for i in K32 for j in K32 if i<j]; print("  after",s,[round(float(p[n]/np.median(p[K32])),2) for n in TWO],"largest of the 32 %.2f"%(p[K32].max()/np.median(p[K32])),"| r of the two %.2f, pairs of the 32: median %.2f largest %.2f"%(r[TWO[0],TWO[1]],np.median([r[i,j] for i,j in iu]),max(r[i,j] for i,j in iu)))
# ---------- 4. where: change of density at the atoms, the two against the 32
key=[a[0]+str(a[1]) for a in AT]; ru=list(dict.fromkeys(key)); ix=np.array([ru.index(k) for k in key]); ct=np.bincount(ix); Z6=np.array([gemmi.Element(a[3]).atomic_number for a in AT])
def prof(X):
    p=np.zeros((N,len(ru)));s_=np.zeros_like(p);w=np.zeros((N,len(WAT)))
    for n in range(N): m=gm(X[:,n]); v=at(m,X0_); p[n]=np.bincount(ix,v**2)/ct; s_[n]=np.bincount(ix,v)/ct; w[n]=at(m,XW)
    return p,s_,w
ref_=lambda B,occ:None
q4=1/d**2/4; ow=gemmi.Element("O").it92; sg_=np.linspace(.05,1/1.6,400); ff=sum(a*np.exp(-b*sg_**2/4) for a,b in zip(ow.a,ow.b))+ow.c; h0=lambda B,k:(4*np.pi*sg_**2*ff*k*np.exp(-B*sg_**2/4)).sum()*(sg_[1]-sg_[0]); hr=np.array([np.mean([h0(AT[i][5],Z6[i]/8) for i in np.where(ix==j)[0]]) for j in range(len(ru))]); hw=np.array([h0(w[5],1.) for w in WAT]); out={}
for s in ("movement","density"):
    p,sv,w=prof(R_[s]); out[s]=(p,sv,w); lp=np.sqrt(p); mu=lp[K32].mean(0); sd=lp[K32].std(0); t=(lp-mu)/np.maximum(sd,np.median(sd)*.7); both=np.minimum(t[TWO[0]],t[TWO[1]]); mx=lp[K32].max(0); o=np.argsort(-both)
    print("\nafter",s,": residues where both exceed all 32 crystals:",sum((lp[TWO]>mx).all(0)),"of",len(ru),"| by chance about %.1f"%(len(ru)*2/(34*33))); print("   strongest: size against the 32 in sd for each; mean density change at the atoms as a fraction of the atoms' own density for each, and range in the 32")
    for j in o[:22]: print("   %s  %.1f %.1f | %+.2f %+.2f | 32: %+.2f to %+.2f"%(ru[j],*t[TWO,j],*(sv[TWO,j]/hr[j]),(sv[K32,j]/hr[j]).min(),(sv[K32,j]/hr[j]).max()))
    fw=w/hw; m2,s2=fw[K32].mean(0),fw[K32].std(0); tz=(fw-m2)/np.maximum(s2,np.median(s2)*.7); bw_=np.where(np.sign(tz[TWO[0]])==np.sign(tz[TWO[1]]),np.minimum(abs(tz[TWO[0]]),abs(tz[TWO[1]])),0); o=np.argsort(-bw_); print("   waters outside the range of the 32 in both, same sign:",int((((fw[TWO]>fw[K32].max(0)).all(0))|((fw[TWO]<fw[K32].min(0)).all(0))).sum()),"of",len(WAT))
    trp=cKDTree(X0_)
    for j in o[:16]: dj,i=trp.query(XW[j]); print("   HOH %d %+.2f %+.2f | 32: %+.2f to %+.2f | %.1f A from %s%d %s"%(WAT[j][1],fw[TWO[0],j],fw[TWO[1],j],fw[K32,j].min(),fw[K32,j].max(),dj,AT[i][0],AT[i][1],AT[i][2]))
    if s=="movement": print("   loops, size against the 32 in sd (mean of the two)",{a:round(float(t[TWO][:,[ru.index(c+str(i)) for i in r if c+str(i) in ru]].mean()),1) for a,c,r in (("start A","A",range(1,7)),("start B","B",range(1,7)),("Lys102 A","A",range(99,107)),("Lys102 B","B",range(99,107)),("Ile131 A","A",range(128,135)),("Ile131 B","B",range(128,135)),("Phe156 A","A",range(154,159)),("Phe156 B","B",range(154,159)),("all","A",range(1,170)))})
# ---------- 5. peaks in the average difference map of the two
Pc,Ic,Oc=copies(X0_); tr_=cKDTree(Pc); Wc,Iw,_=copies(XW); trw=cKDTree(Wc)
def peaks(v,name,lim=None,top=40):
    m=gm(v); s=m.std(); nl=[abs(x).max()/x.std() for x in (gm(v*rg.choice([-1.,1.],len(v))) for _ in range(20))]; lim=np.quantile(nl,.95); SH=np.array(m.shape); a=abs(m)/s; pk=np.argwhere((a==maximum_filter(a,5,mode="wrap"))&(a>lim)); val=(m/s)[tuple(pk.T)]; done=[];o=[]
    for t in np.argsort(-abs(val)):
        f=pk[t]/SH; im=np.array([(np.array(g.rot)/24)@f+np.array(g.tran)/24 for g in GO])
        if any((np.linalg.norm(((im-h+.5)%1-.5)@ORT.T,axis=1)<.9).any() for h in done): continue
        done.append(f); x=f@ORT.T; dd,ii=tr_.query(x,k=40); near=[]
        for u,w_ in zip(dd,ii):
            k="%s%d %s%s"%(AT[Ic[w_]][0],AT[Ic[w_]][1],AT[Ic[w_]][2],""); r=k.split()[0]
            if r not in [q[0].split()[0] for q in near]: near.append((k,round(float(u),1)))
            if len(near)==3: break
        dw,iw=trw.query(x); o.append((x,float(val[t]),float(m[tuple(pk[t])]),near,float(dw),int(WAT[Iw[iw]][1])))
    print("\n%s: limit %.1f sd, peaks %d, positive %d"%(name,lim,len(o),sum(q[1]>0 for q in o))); mp=[gm(R_["movement"][:,n]) for n in range(N)] if name.startswith("average") else None
    for x,sd_,h,near,dw,iw in o[:top]:
        e=""
        if mp is not None: vv=np.array([at(q,x[None])[0]/q.std() for q in mp]); e="| the two %+.1f %+.1f, the 32 %+.1f to %+.1f"%(*vv[TWO],vv[K32].min(),vv[K32].max())
        print("   %+.1f sd %+.2f e/A3 | near %s | water %.1f HOH %d %s"%(sd_,h,near,dw,iw,e))
    return o
av=R_["movement"][:,TWO].mean(1); pk=peaks(av,"average map of the two, movement and B taken out"); av2=R_["density"][:,TWO].mean(1); peaks(av2,"map of the two after the density components as well",top=20)
for n in TWO: print("P%s alone, strongest"%nm[n],[(round(q[1],1),q[3][0],"HOH %d"%q[5] if q[4]<1 else "") for q in peaks(R_["movement"][:,n]-0,"P%s"%nm[n],top=0)[:14]])
r_=R_["movement"]; print("\nwhat the two do not share: r of their maps %.2f"%np.corrcoef((r_*W[:,None])[:,TWO].T)[0,1]); peaks(r_[:,TWO[0]]-r_[:,TWO[1]],"P%s minus P%s"%(nm[TWO[0]],nm[TWO[1]]),top=8)
# does any of the 32 lean the same way?
X=r_*W[:,None]; u=(X[:,TWO].mean(1)); al=X.T@u/(u@u); print("amount of the pattern of the two in each crystal",{nm[n]:round(float(al[n]),2) for n in np.argsort(-al)[:10]},"lowest",round(float(al.min()),2)); regA=np.array([ru.index(x) for x in ("A3","A4","A5")])
pickle.dump(dict(out=out,ru=ru,hr=hr,al=al,pk=pk,R=R_,A2=A2,s32=s32),open(DA/"two.pkl","wb"),protocol=4)
mt=gemmi.Mtz(with_base=True); mt.spacegroup=SG; mt.set_cell_for_all(CELL); mt.add_dataset("maps"); pd=np.degrees(np.angle(ph)); cl=[H.astype(np.float32)]
for name,v in [("TWO",av),("TWO_DENS",av2)]+[(nm[n],r_[:,n]) for n in TWO]: mt.add_column("F"+name,"F"); mt.add_column("P"+name,"P"); y=v*fs*np.where(cen,1.,2.); cl.append(np.c_[abs(y),np.where(y<0,(pd+180)%360,pd%360)].astype(np.float32))
mt.set_data(np.concatenate(cl,1)); mt.write_to_file("mac1_two_crystals.mtz"); print("map file",mt.nreflections)
