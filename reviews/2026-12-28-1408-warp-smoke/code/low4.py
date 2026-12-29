import sys; sys.path.insert(0,".")
import low1; from low1 import *
from scipy.ndimage import gaussian_filter
from scipy.stats import spearmanr
HITS=["1908","2385","0604","2074","1864","1913","1936","0577"]; B=base(); S,_=pickle.load(open(LO/"stein.pkl","rb")); f=np.where(cen,1.,.5); S={x:{k:v*f for k,v in q.items()} for x,q in S.items()}; Q=pickle.load(open(DA/"two.pkl","rb")); nm=[i[-4:] for i in IDS[:34]]; Rs={h:pickle.load(open(LO/("res_%s.pkl"%h),"rb")) for h in HITS}
ec=np.r_[L["ec"],M["ec"]]; print("earlier map against Stein by size of the model amplitude")
for x in ("1908","0604","0102"):
    b=Rs[x]["R"]["movement"] if x in Rs else Q["R"]["movement"][:,nm.index(x)]; a=S[x]["movement"]; print("  P"+x,[("e %.1f-%.1f"%(lo,hi),"share of refl %.2f"%k.mean(),"r %.2f"%np.corrcoef(a[k],b[k])[0,1],"rms earlier %.3f Stein %.3f"%(b[k].std(),a[k].std())) for lo,hi in ((0,.15),(.15,.4),(.4,.8),(.8,9)) for k in ((ec>=lo)&(ec<hi),)])
# P0102 and P0113 in Stein maps
pk=[p for p in Q["pk"] if p[1]>0]; X=np.array([p[0] for p in pk]); lab=[p[3][0][0] for p in pk]; tr=[x for x in nm if x not in ("0102","0113")]
hw=[gm(column(["O"],x[None],25.))[tuple(np.round(((x@FRC.T)%1)*np.array(gm(ph.real*0).shape)).astype(int)%np.array(gm(ph.real*0).shape))] for x in X]
for s in ("movement","density"):
    V={x:at(gm(S[x][s]),X) for x in nm}; print("\nStein, after",s,", e/A3 at the four places of the two crystals, water of full occupancy there",np.round(hw,2).tolist())
    for j,l in enumerate(lab): r=np.array([V[x][j] for x in tr]); print("   %s: P0102 %+.3f P0113 %+.3f | the 32: sd %.3f, range %+.3f to %+.3f | as part of a water %.2f %.2f"%(l,V["0102"][j],V["0113"][j],r.std(),r.min(),r.max(),V["0102"][j]/hw[j],V["0113"][j]/hw[j]))
    mp={x:gm(S[x][s],2.5) for x in nm}; SH=mp["0067"].shape; vox=np.array([CELL.a,CELL.b,CELL.c])/SH; G_=np.stack(np.meshgrid(*[np.arange(a)/a for a in SH],indexing="ij"),-1).reshape(-1,3)@ORT.T; free=trp.query(G_)[0].reshape(SH)>1.8; sm={x:gaussian_filter(m,1./vox,mode="wrap")/m.std() for x,m in mp.items()}; A=np.array([sm[x] for x in tr]); mu,sd=A.mean(0),A.std(0,ddof=1); fl=np.median(sd[free])*.7
    for x in ("0102","0113"):
        z=np.where(free,(sm[x]-mu)/np.maximum(sd,fl),-99); o=[]; zz=z.copy()
        for _ in range(5):
            i=np.unravel_index(zz.argmax(),SH); p=(np.array(i)/np.array(SH))@ORT.T; j=Ic[trp.query(p)[1]]; o.append(("%s%d %s"%(AT[j][0],AT[j][1],AT[j][2]),round(float(zz[i]),1),round(float(cKDTree(copies(X)[0]).query(inb(p[None])[0])[0]),1))); near=cKDTree(copies(p[None])[0]).query(G_)[0].reshape(SH)<3; zz[near]=-99
        print("   P%s blind, strongest places against the 32 (place, base levels, distance to the four)"%x,o)
r={x:np.corrcoef([S[x]["movement"][::1]*fs,S["0113"]["movement"]*fs])[0,1] for x in nm}; print("\nr of the Stein maps with P0113: P0102 %.2f, next %s"%(r["0102"],sorted([round(v,2) for k,v in r.items() if k not in ("0102","0113")])[-1]))
# slices for the figure
fig={}
for h in HITS:
    g=Rs[h]["G"][0]; x=g["x"]; c=x.mean(0); u=np.linalg.svd(x-c)[2]; t=np.linspace(-8,8,97); P=c+t[:,None,None]*u[0]+t[None,:,None]*u[1]; m=gm(S[h]["movement"]); ref_=np.array([at(gm(S[y]["movement"]),P.reshape(-1,3)).reshape(97,97) for y in nm]); xx=(X0_-c); im=copies(X0_)[0]; j=im[np.linalg.norm(im-(inb(c[None])[0]),axis=1)<12]-inb(c[None])[0]; fig[h]=dict(m=at(m,P.reshape(-1,3)).reshape(97,97),base=np.sqrt((ref_**2).mean(0)),lig=(x-c)@u.T,el=g["el"],prot=j@u.T,x=x)
pickle.dump(fig,open(LO/"fig.pkl","wb")); print("DONE")
