"""One model, 34 crystals: gradient, Tweedie and Stein coefficients per crystal from the intensities (phridge posterior_moments and stein_response), 20 to 1.6 A. Then: what do the 34 maps share?"""
import sys; sys.path.insert(0,".")
import hi2; from hi2 import *
from collections import Counter
from scipy.ndimage import maximum_filter
from phridge.contrib.intensity_ll.maps import posterior_moments
from phridge.contrib.intensity_ll.stein import stein_response
L=prep(); M=high(); cat=lambda k:np.concatenate([np.asarray(L[k]),np.asarray(M[k])]); cen=cat("cen"); sh=np.r_[L["shell"],M["shell"]+NS]; S2=2*NS; ob=cat("obs"); Zo=cat("Zo"); sZ=cat("sZ"); ec=cat("ec").copy(); n=len(ec); H=np.r_[L["hkl"],M["hkl"]].astype(np.int32); d=cat("dref"); fs=np.sqrt(cat("eps")*cat("Sig")); ph=cat("phase"); dbl=np.where(cen,1.,2.); t_=lambda x:torch.as_tensor(np.asarray(x,float))
ne=np.array([np.sqrt((ec[sh==s]**2).mean()) for s in range(S2)])[sh]; ec=ec/ne; f=DH/"tw.npz"
if not f.exists():
    G=np.zeros((n,N),np.float32); C=G.copy(); S=G.copy(); SA=np.zeros((S2,N)); RR=np.zeros((S2,N)); E1=G.copy()
    for m in range(N):
        o=np.where(ob[:,m])[0]; k=np.array([Zo[o,m][sh[o]==s].mean() for s in range(S2)])[sh[o]]; z=Zo[o,m]/k; s_=sZ[o,m]/k; gr=np.r_[np.linspace(.8,.95,7),np.linspace(.955,.995,17)]; ll=np.array([np.bincount(sh[o],log_likelihood_normal(t_(ec[o]),t_(np.full(len(o),a)),t_(z),t_(s_),torch.as_tensor(cen[o])).numpy(),S2) for a in gr]); SA[:,m]=gr[ll.argmax(0)]; sa=SA[sh[o],m]
        p=posterior_moments(t_(ec[o]),t_(sa),t_(z),t_(s_),torch.as_tensor(cen[o])); c_=p.Em_mean.numpy()-sa*ec[o]; r=stein_response(t_(ec[o]),t_(sa),t_(s_),torch.as_tensor(cen[o]),sh[o],n_draws=2,seed=m).response.numpy(); C[o,m]=c_*np.sqrt(k); S[o,m]=c_/r*np.sqrt(k); G[o,m]=p.score.numpy()/np.sqrt(k); RR[:,m]=[np.median(r[(sh[o]==s)&~cen[o]]) for s in range(S2)]; E1[o,m]=p.E_mean.numpy()*np.sqrt(k)
        print(IDS[m],"sigma_A",SA[[0,9,19],m].round(3).tolist(),"Stein response",RR[[0,9,19],m].round(3).tolist(),flush=True)
    np.savez(f,G=G,C=C,S=S,SA=SA,RR=RR,E=E1)
z_=np.load(f); G,C,S,E1=[z_[k].astype(float) for k in "GCSE"]; al=ob.all(1); print("reflections",n,"seen in all 34 crystals",int(al.sum()),"| sigma_A median %.3f | Stein response, median %.3f"%(np.median(z_["SA"]),np.median(z_["RR"])))
# classic Fo-Fc for comparison
cl=np.where(ob,np.sqrt(np.maximum(Zo,0)),0); r=[]
for m in range(N): o=ob[:,m]; D_=np.array([(cl[o&(sh==s),m]*ec[o&(sh==s)]).sum()/(ec[o&(sh==s)]**2).sum() for s in range(S2)])[sh]; r.append(np.corrcoef(((cl[:,m]-D_*ec))[o],S[o,m])[0,1])
print("Stein map against plain Fo-Fc, r median %.4f lowest %.4f"%(np.median(r),min(r)))
w=fs*np.sqrt(dbl); A_=al
def share(X,name):
    Y=(X*w[:,None])[A_]; cc=np.corrcoef(Y.T); iu=np.triu_indices(N,1); mu=Y.mean(1); tot=(Y**2).mean(); com=((mu**2).mean()-Y.var(1,ddof=1).mean()/N); print(name,"pairs of maps, r: median %.3f lowest %.3f highest %.3f | share of the power common to all %.3f"%(np.median(cc[iu]),cc[iu].min(),cc[iu].max(),com/tot)); return Y,mu,cc
Yg,_,_=share(G,"gradient"); Yc,_,_=share(C,"Tweedie "); Y,mu,cc=share(S,"Stein   ")
print("measurement error, share of the power in a Stein map %.4f"%(np.mean([(((2*.5*sZ[A_,m]/np.sqrt(np.maximum(Zo[A_,m],.02)))*w[A_]*np.where(cen[A_],.5,1))**2).mean()/(Y[:,m]**2).mean() for m in range(N)])))
# ---- what is left per crystal, and is it the common map leaking in?
dv=Y-mu[:,None]; sa_=sh[A_]; e_=(ec*ne*w)[A_]; XS=np.array([(sa_==s)*e_ for s in range(S2)]).T; XM=np.array([(sa_==s)*mu for s in range(S2)]).T
def rem(X,y): return y-X@np.linalg.lstsq(X,y,rcond=None)[0]
v0=(dv**2).sum(); d1=rem(XS,dv); d2=rem(XM,d1); d3=rem(np.c_[XS,XM],dv); print("deviation of single crystals from the common map: %.3f of the power of a map. Of this, scale and B of the model by shell %.3f, the common map itself by shell %.3f, both %.3f"%(v0/(Y**2).sum(),1-(d1**2).sum()/v0,1-(rem(XM,dv)**2).sum()/v0,1-(d3**2).sum()/v0))
rg=np.random.default_rng(0); print("   reference: a random map in place of the common one %.4f"%(1-(rem(np.array([(sa_==s)*rg.permutation(mu) for s in range(S2)]).T,dv)**2).sum()/v0)); b=np.linalg.lstsq(np.c_[XS,XM],dv,rcond=None)[0][S2:]; print("   size of the common map in each crystal, relative to the mean: sd over crystals by shell",b.std(1).round(3).tolist())
print("   per crystal, share of the deviation that is the common map",(1-(d3**2).sum(0)/(d1**2).sum(0)).round(3).tolist())
# shared directions among the deviations
wk=pickle.load(open(DH/"all"/"work.pkl","rb")); An=wk["A"]; F=pickle.load(open(DM/"k33_d0_all.pkl","rb"))["F"]; q_=lambda X:np.linalg.qr(X-X.mean(0))[0]
half=rg.random(len(dv))<.5
def pcs(X,nm):
    X=X/np.sqrt((X**2).mean(0)); K=X.T@X/len(X); l,v=np.linalg.eigh(K); l,v=l[::-1],v[:,::-1]; nr=np.array([np.linalg.eigvalsh((lambda Z:Z.T@Z/len(Z))(X*rg.choice([-1.,1.],X.shape)))[::-1][:6] for _ in range(20)]).max(0); print(nm,"eigenvalues",l[:7].round(2).tolist(),"of 34 | largest by chance",nr[:3].round(2).tolist()); Ka=X[half].T@X[half];Kb=X[~half].T@X[~half]; va=np.linalg.eigh(Ka)[1][:,::-1]; vb=np.linalg.eigh(Kb)[1][:,::-1]; print("   the same crystal pattern from two halves of the reflections, principal cosines of 5",np.linalg.svd(va[:,:5].T@vb[:,:5],compute_uv=False).round(3).tolist())
    for nn,B in (("density numbers",An),("warp numbers",F.al),("B field numbers",F.be),("rigid and stretch",F.c[:,F.fx[:24]])): print("   first 3 against",nn,np.linalg.svd(v[:,:3].T@q_(B),compute_uv=False).round(2).tolist()[:3])
    return X@v[:,:6],v
print(); P1,v1=pcs(d1,"deviations after scale"); 
# where, in space
def gmap(v): return np.array(gemmi.ComplexAsuData(CELL,SG,H[A_],(v/np.sqrt(dbl[A_])*dbl[A_]*ph[A_]).astype(np.complex64)).transform_f_phi_to_map(sample_rate=3.),copy=True)
m0=gmap(mu); SH=np.array(m0.shape); g=np.stack(np.meshgrid(*[np.arange(a)/a for a in SH],indexing="ij"),-1).reshape(-1,3)@ORT.T; Pc,Ic,_=copies(X0_); tr=cKDTree(Pc); Wc,Iw,_=copies(XW); trw=cKDTree(Wc); dp=tr.query(g)[0]; dw=trw.query(g)[0]; reg={"protein":dp<1.2,"waters":(dw<1.2)&(dp>=1.6),"near":(dp>=1.2)&(dp<3.5)&(dw>=1.2),"bulk":(dp>=3.5)&(dw>=1.4)}
def pw(m): m=m.ravel()**2; m=m/m.mean(); return {a:round(float(m[k].mean()),2) for a,k in reg.items()}
print("\npower per volume: common map",pw(m0),"| noise",pw(gmap(rg.normal(size=len(mu))*np.sqrt((mu**2).mean())))); print("   deviations of single crystals, median",{k:round(float(np.median([pw(gmap(d1[:,m]))[k] for m in range(0,N,2)])),2) for k in reg}); 
for j in range(4): print("   shared direction",j+1,pw(gmap(P1[:,j])))
pol=np.isin([a[3] for a in AT],["N","O","S"]); trp=cKDTree(Pc[pol[Ic]]); Ip=Ic[pol[Ic]]; lab=lambda i:"%s%d %s"%(AT[i][0],AT[i][1],AT[i][2])
def peaks(m,lim,top):
    s=m.std(); a=abs(m)/s; pk=np.argwhere((a==maximum_filter(a,5,mode="wrap"))&(a>lim)); v=(m/s)[tuple(pk.T)]; done=[];o=[]
    for t in np.argsort(-abs(v)):
        f_=pk[t]/SH; im=np.array([(np.array(q.rot)/24)@f_+np.array(q.tran)/24 for q in GO])
        if any((np.linalg.norm(((im-h_+.5)%1-.5)@ORT.T,axis=1)<.9).any() for h_ in done): continue
        done.append(f_); x=f_@ORT.T; d1_,i1=tr.query(x); d2_,i2=trw.query(x); dh,ih=trp.query(x); k="water" if d2_<1. and d2_<d1_ else "on protein" if d1_<1.2 else "beside protein" if d1_<2.3 else "empty, bonded" if (2.3<=dh<=3.5 or 2.3<=d2_<=3.5) and d2_>1.6 else "beside water" if d2_<=1.6 else "empty"; o.append((tuple(pk[t]),float(v[t]),k,float(d1_),lab(Ic[i1]),float(d2_),int(WAT[Iw[i2]][1]),float(v[t]*s/CELL.volume*1.)))
        if len(o)>=top: break
    return o
sn=[abs(x).max()/x.std() for x in (gmap(mu*rg.choice([-1.,1.],len(mu))) for _ in range(20))]; lim=np.quantile(sn,.95); pk=peaks(m0,lim,400); print("\ncommon map: limit %.1f sd, peaks"%lim,len(pk),"positive",sum(p[1]>0 for p in pk),Counter((p[2],"+" if p[1]>0 else "-") for p in pk)); own=np.array([[(lambda q:q)(0)]]); maps=[gmap(Y[:,m]) for m in range(N)]; sd=[x.std() for x in maps]
for p in pk[:40]: h=np.array([x[p[0]]/s for x,s in zip(maps,sd)]); print("   %+.1f sd %s | %.1f A from %s | water %.1f HOH %d | above 4 sd in %d of 34, range %.1f to %.1f"%(p[1],p[2],p[3],p[4],p[5],p[6],int((h*np.sign(p[1])>4).sum()),h.min(),h.max()))
print("residues near peaks of the common map",Counter(p[4].split()[0] for p in pk).most_common(25)); print("\npeaks of the shared directions among the deviations")
for j in range(3):
    m=gmap(P1[:,j]); l_=np.quantile([abs(x).max()/x.std() for x in (gmap(P1[:,j]*rg.choice([-1.,1.],len(mu))) for _ in range(20))],.95); pp=peaks(m,l_,60); print("direction",j+1,"limit %.1f"%l_,len(pp),Counter(p[2] for p in pp)); [print("   %+.1f sd %s | %.1f A from %s | water %.1f HOH %d"%p[1:7]) for p in pp[:12]]
# ---- does the shared pattern depend on the reflection itself?
T=np.concatenate([wk["low"]["T"]/wk["low"]["g"][:,None],wk["high"]["T"]/wk["high"]["g"][:,None]])[A_]; print("\nT against the common map, r after sign",[round(float(np.corrcoef(T[:,j]*w[A_],mu)[0,1]),3) for j in range(3)],"T against the first six shared directions, multiple r",[round(float(np.sqrt(1-(rem(P1,T[:,j]*w[A_])**2).sum()/((T[:,j]*w[A_])**2).sum())),2) for j in range(3)])
te=rg.random(len(mu))<.3; ob_=ec[A_]; cm=mu/w[A_]; bi=lambda x,k:np.digitize(x,np.quantile(x,np.linspace(0,1,k+1)[1:-1]))
for nm,key in (("size of F and of the common difference, 12 x 12",bi(ob_,12)*12+bi(cm,12)),("resolution and size of F",sh[A_]*12+bi(ob_,12))):
    out=[]
    for j in range(3): t=T[:,j]; mn=np.bincount(key[~te],t[~te],key.max()+1)/np.maximum(np.bincount(key[~te],minlength=key.max()+1),1); out.append(round(float(1-((t-mn[key])[te]**2).sum()/(t[te]**2).sum()),3))
    print("   share of the density pattern given by",nm,"on held-out reflections",out)
ix={tuple(h):i for i,h in enumerate(H[A_].tolist())}; ref=gemmi.ReciprocalAsu(SG)
for nm,dl in (("next along h or k",(1,0,0)),("next along l",(0,0,1)),("two along l",(0,0,2))):
    a=[];b_=[]
    for h,i in ix.items(): q=tuple(ref.to_asu([h[0]+dl[0],h[1]+dl[1],h[2]+dl[2]],GO)[0]); jx=ix.get(q); (a.append(i),b_.append(jx)) if jx is not None else None
    a=np.array(a);b_=np.array(b_); y=T/np.maximum(ob_,.3)[:,None]; print("   relative change of neighbours,",nm,"r",[round(float(np.corrcoef(y[a,j],y[b_,j])[0,1]),3) for j in range(3)],"in absolute form",[round(float(np.corrcoef(T[a,j],T[b_,j])[0,1]),3) for j in range(3)])
# ---- file for Coot
mt=gemmi.Mtz(with_base=True); mt.spacegroup=SG; mt.set_cell_for_all(CELL); mt.add_dataset("maps"); pd=np.degrees(np.angle(ph[A_])); cols=[H[A_].astype(np.float32)]
def add(name,v): mt.add_column("F"+name,"F"); mt.add_column("P"+name,"P"); u=v/np.sqrt(dbl[A_]); cols.append(np.c_[np.abs(u),np.where(u<0,(pd+180)%360,pd%360)].astype(np.float32))
add("COMMON",mu); [add("DEV%d"%(j+1),P1[:,j]) for j in range(3)]; [add(IDS[m][-4:],Y[:,m]) for m in range(N)]; [add("D"+IDS[m][-4:],d1[:,m]) for m in range(N)]; mt.set_data(np.concatenate(cols,1)); mt.write_to_file("mac1_stein_maps.mtz"); print("file written",mt.nreflections,"reflections",len(mt.columns),"columns")
