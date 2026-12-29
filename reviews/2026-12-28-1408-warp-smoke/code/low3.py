"""Stein maps against the frozen series, e/A3, and the base level: what the same series leaves unexplained in the 34 DMSO crystals at the same place."""
import sys; sys.path.insert(0,".")
import low1; from low1 import *
from scipy.ndimage import gaussian_filter
from phridge.contrib.intensity_ll.maps import posterior_moments
from phridge.contrib.intensity_ll.stein import stein_response
B=base(); t_=lambda x:torch.as_tensor(np.asarray(x,float)); ST=("scale","movement","density"); GRD=np.r_[np.linspace(.8,.95,7),np.linspace(.955,.995,17),.9965,.998,.999]
def stein(m,z,gs,R,off,n):
    """prediction of the series with the crystal's own scale and B, then the Stein estimate of what is missing, in normalised amplitude"""
    s_=m["shell"]; ob=m["obs"][:,n]; XX=lam_xx(m); D=np.ones(NS); be=np.full(NS,.004); c0=np.zeros(R.shape[1])
    for _ in range(6): y,w=newton(m,m["Zo"][:,n],m["sZ"][:,n],z,D[s_],be[s_],(off+R@c0)*gs+0j); w=np.where(ob,w,0); Bn=np.c_[XX*z[:,None],R*gs[:,None]]; q=np.linalg.solve((Bn*w[:,None]).T@Bn+1e-6*np.eye(Bn.shape[1]),(Bn*w[:,None]).T@y); D*=1+np.clip(q[:NS],-.3,.3); c0+=q[NS:]
    e=np.abs(z+(off+R@c0)*gs); o=np.where(ob)[0]; sh_=s_[o]; k=np.array([m["Zo"][o,n][sh_==s].mean() for s in range(NS)])[sh_]; ne=np.array([np.sqrt((e[o][sh_==s]**2).mean()) for s in range(NS)])[sh_]; ec=e[o]/ne; Z=m["Zo"][o,n]/k; S=m["sZ"][o,n]/k; ce=torch.as_tensor(m["cen"][o]); ll=np.array([np.bincount(sh_,log_likelihood_normal(t_(ec),t_(np.full(len(o),a)),t_(Z),t_(S),ce).numpy(),NS) for a in GRD]); sA=GRD[ll.argmax(0)][sh_]; p=posterior_moments(t_(ec),t_(sA),t_(Z),t_(S),ce); c=p.Em_mean.numpy()-sA*ec; r=stein_response(t_(ec),t_(sA),t_(S),ce,sh_,n_draws=2,seed=n).response.numpy(); out=np.zeros(len(e)); out[o]=c/r*np.sqrt(k)/gs[o]; return np.nan_to_num(out),GRD[ll.argmax(0)],np.median(r)
def allst(fits,n,Xn,kh):
    o={};q={}
    for s in ST:
        c,a,_=fits[s]; de=s=="density"; a=a if de else np.zeros(3); src_=F if de else F.snap; l,sl,rl=stein(L,src_.z+(F.T@a if de else 0),src_.gsc,np.asarray(L["R0"]).real,Xn@c,n); h,s2,r2=stein(M,B["z"]+B["T"]@a,B["gsc"],nuis(M,kh),sum(pred(kh,c,0,F,0)),n); o[s]=np.r_[l,h]; q[s]=(np.median(np.r_[sl,s2]),rl,r2)
    return o,q
HITS=["1908","2385","0604","2074","1864","1913","1936","0577"]
if __name__=="__main__":
    t0=time.time(); _,F34=pickle.load(open(LO/"ref34.pkl","rb")); S={}; Q_={}; nm=[i[-4:] for i in IDS[:34]]
    Rs={h:pickle.load(open(LO/("res_%s.pkl"%h),"rb")) for h in HITS}
    S,Q_=pickle.load(open(LO/"stein.pkl","rb"))
    for x in S:                       # the response is 1/2 for acentric reflections, so c/r already holds the factor 2 that gm applies
        for k_ in S[x]: S[x][k_]=S[x][k_]*np.where(cen,1.,.5)
    e_=np.concatenate([.5*np.median(L["sZ"][:,K32],1)/np.maximum(np.sqrt(np.maximum(np.median(L["Zo"][:,K32],1),0)),.15),.5*np.median(M["sZ"][:,K32],1)/np.maximum(np.sqrt(np.maximum(np.median(M["Zo"][:,K32],1),0)),.15)])
    for h in HITS:
        a_,b_=S[h]["movement"],Rs[h]["R"]["movement"]; w_=fs*np.sqrt(np.where(cen,1,2)); print("P%s Stein against the earlier map, r: best measured third %.2f, middle %.2f, worst %.2f | slope of the best third %.2f | power held by the worst third: Stein %.2f, earlier %.2f"%(h,*[np.corrcoef((a_*w_)[k],(b_*w_)[k])[0,1] for k in (e_<np.quantile(e_,.33),(e_>=np.quantile(e_,.33))&(e_<np.quantile(e_,.67)),e_>=np.quantile(e_,.67))],(lambda k:(a_[k]@b_[k])/(b_[k]@b_[k]))(e_<np.quantile(e_,.33)),*[((c*w_)[e_>=np.quantile(e_,.67)]**2).sum()/((c*w_)**2).sum() for c in (a_,b_)]))
    tr32=[x for x in nm if x not in ("0102","0113")]; old=lambda x,s:np.corrcoef(S[x][s],Rs[x]["R"][s])[0,1]; print("Stein against the earlier residual, r",[round(old(h,"movement"),3) for h in HITS]); print("sigma_A after movement and B, Stein response low, high:",{h:[round(float(v),2) for v in Q_[h]["movement"]] for h in HITS+["0110","0102"]})
    pg=None; res={}
    for s in ST:
        mp={x:gm(S[x][s],2.5).astype(np.float32) for x in S}
        if pg is None:
            SH=mp["0067"].shape; G_=np.stack(np.meshgrid(*[np.arange(a)/a for a in SH],indexing="ij"),-1).reshape(-1,3)@ORT.T; dp=trp.query(G_)[0].reshape(SH); free=dp>1.8; vox=np.array([CELL.a,CELL.b,CELL.c])/SH; pg=1
        rm={x:float(m.std()) for x,m in mp.items()}; D32=np.array([rm[x] for x in tr32]); print("\n==",s,"| rms of a map, e/A3: 32 DMSO median %.4f (range %.4f to %.4f), P0102 %.4f P0113 %.4f | ligand crystals %s"%(np.median(D32),D32.min(),D32.max(),rm["0102"],rm["0113"],{h:round(rm[h],4) for h in HITS}))
        for h in HITS:
            for ch in dict.fromkeys(g["ch"] for g in Rs[h]["G"]):
                g_=[g for g in Rs[h]["G"] if g["ch"]==ch]; g=g_[0]; w_=1/len(g_); fc=gm(sum(w_*column(q["el"],q["x"],q["B"]) for q in g_),2.5); x=np.concatenate([q["x"] for q in g_]); v=at(mp[h],x); full=at(fc,x).mean(); d_=np.array([at(mp[y],x) for y in nm]); dm=d_.mean(1); loc=np.sqrt((d_**2).mean()); print("  P%s molecule %s: density at the atoms %+.3f e/A3, strongest atom %+.3f | DMSO at the same atoms: mean %+.3f sd %.3f largest crystal %+.3f, base level per atom (rms) %.3f | ratio to base %.1f | as occupancy %.3f, base %.3f"%(h,ch,v.mean(),v.max(),dm.mean(),dm.std(),dm.max(),loc,v.mean()/loc,v.mean()/full,loc/full)); res[(s,h)]=(v,d_,full)
        # blind: smoothed over 1 A, against the 34 at every position
        sm={x:gaussian_filter(m,1./vox,mode="wrap")/rm[x] for x,m in mp.items()}; A=np.array([sm[x] for x in nm]); mu=A.mean(0); sd=A.std(0,ddof=1); fl=np.median(sd[free])*.7; null=[]
        def top(z): z=np.where(free,z,-99); i=np.unravel_index(z.argmax(),z.shape); return float(z[i]),(np.array(i)/np.array(SH))@ORT.T
        for i,x in enumerate(nm): k=np.arange(34)!=i; null.append((top((A[i]-A[k].mean(0))/np.maximum(A[k].std(0,ddof=1),fl))[0],x))
        null.sort(reverse=True); print("  blind search, largest blob in units of the local base level. DMSO crystals, each against the others:",[(x,round(v,1)) for v,x in null[:5]],"median %.1f"%np.median([v for v,_ in null]))
        for h in HITS:
            z=(sm[h]-mu)/np.maximum(sd,fl); v,x=top(z); lt=cKDTree(copies(np.concatenate([g["x"] for g in Rs[h]["G"]]))[0]); dl=lt.query(inb(x[None])[0])[0]; dd=lt.query(G_)[0].reshape(SH); at_l=float(z[(dd<1.)&free].max()); away=float(np.where(free&(dd>4),z,-99).max()); i_=Ic[trp.query(x)[1]]; print("     P%s top %.1f, %.1f A from the ligand, near %s%d | best on the ligand %.1f, best further than 4 A %.1f | DMSO crystals above the ligand value %d of 34"%(h,v,dl,AT[i_][0],AT[i_][1],at_l,away,sum(q[0]>=at_l for q in null))); res[("blind",s,h)]=(v,dl,at_l,away)
        res[("null",s)]=null; res[("rms",s)]=rm
    pickle.dump(res,open(LO/"stein_res.pkl","wb")); print("DONE %.0fs"%(time.time()-t0))
