"""Is the shared pattern twinning? P 43 allows the twin law k,h,-l. A crystal with twin fraction a has I(h) = (1-a) J(h) + a J(k,h,-l), so differences between crystals follow J(twin mate) - J(h)."""
import sys; sys.path.insert(0,".")
import hi2; from hi2 import *
M=high(); L=prep(); P=[pickle.load(open(DM/("k33_d0_%d.pkl"%k),"rb")) for k in range(6)]; Q=[pickle.load(open(DH/("t%d.pkl"%k),"rb")) for k in range(6)]
q8={i:v["E"]["density"][0][7]-v["E"]["no density, last fit"][0][7] for p in Q for i,v in p["res"].items()}; v8={i:v["E"]["density"][0][7] for p in Q for i,v in p["res"].items()}; base8={i:v["E"]["B field"][0][7] for p in Q for i,v in p["res"].items()}
print("shell 1.74-1.69 A, density minus movement and B, per split",[[round(float(v8[i]-base8[i]),2) for i in p["te"]] for p in Q])
ref=gemmi.ReciprocalAsu(SG)
def mate(H,op):
    ix={tuple(h):i for i,h in enumerate(H.tolist())}; o=np.full(len(H),-1)
    for i,h in enumerate(H.tolist()): m=tuple(ref.to_asu(op(h),GO)[0]); o[i]=ix.get(m,-1)
    return o
law=lambda h:[h[1],h[0],-h[2]]; full=lambda y,X,w:np.linalg.lstsq(X*np.sqrt(w)[:,None],y*np.sqrt(w),rcond=None)[0]
for nm,m,get in (("20-2.5 A",L,lambda k:(P[k]["F"].z/P[k]["F"].gsc*0+P[k]["F"].z,P[k]["F"].T)),("2.5-1.6 A",M,lambda k:(Q[k]["z"],Q[k]["T"]))):
    H=m["hkl"].astype(int); j=mate(H,law); ok=(j>=0)&(j!=np.arange(len(H))); z,T=get(0); z=np.mean([get(k)[0] for k in range(6)],0); J2=z**2; print(nm,"reflections with a separate mate",int(ok.sum()),"of",len(H),"| r of mean intensity with its twin mate %.3f"%np.corrcoef(J2[ok],J2[j[ok]])[0,1],"| same for the atomic model %.3f"%np.corrcoef(m["ec"][ok]**2,m["ec"][j[ok]]**2)[0,1])
    e2=m["ec"]**2; a=ok; H_=(J2[a]-J2[j[a]])/(J2[a]+J2[j[a]]); Hc=(e2[a]-e2[j[a]])/(e2[a]+e2[j[a]]); print("   Yeates H on the common structure: mean |H| %.3f (0.5 without twinning, acentric), atomic model %.3f"%(abs(H_[~m["cen"][a]]).mean(),abs(Hc[~m["cen"][a]]).mean()))
    X=np.c_[J2,e2,e2[j]][ok]; co=np.linalg.lstsq(X[:,1:],J2[ok],rcond=None)[0]; print("   common intensity = %.3f x model + %.3f x model of the mate; mean twin fraction %.3f"%(co[0],co[1],co[1]/co.sum()))
    d=(J2[j]-J2); rg=np.random.default_rng(0)
    for k in (0,3): z,T=get(k); print("   split",k,"component against twin pattern, r",[round(float(np.corrcoef((2*z*T[:,c])[ok],d[ok])[0,1]),3) for c in range(3)],"best mix of the three r %.3f"%np.corrcoef(((2*z)[:,None]*T)[ok]@np.linalg.lstsq(((2*z)[:,None]*T)[ok],d[ok],rcond=None)[0],d[ok])[0,1])
    sh=m["shell"]; al=[]
    for n in range(N):
        o=ok&m["obs"][:,n]&m["obs"][j,n]; w=1/(m["sZ"][o,n]**2+(.05*J2[o])**2+.01**2); XX=np.c_[lam_xx(m)[o]*J2[o][:,None],d[o]]; Aw=XX*np.sqrt(w)[:,None]; yw=(m["Zo"][o,n])*np.sqrt(w); b=np.linalg.lstsq(Aw,yw,rcond=None)[0]; r=yw-Aw@b; r0=yw-Aw[:,:-1]@np.linalg.lstsq(Aw[:,:-1],yw,rcond=None)[0]; al.append((b[-1],np.sqrt(np.linalg.inv(Aw.T@Aw)[-1,-1]*(r@r)/len(r)),1-(r@r)/(r0@r0)))
    al=np.array(al); print("   twin fraction of each crystal relative to the mean: sd %.4f range %.4f to %.4f, median error %.4f; share of squared residual removed, median %.3f max %.3f"%(al[:,0].std(),al[:,0].min(),al[:,0].max(),np.median(al[:,1]),np.median(al[:,2]),al[:,2].max())); A_=pickle.load(open(DM/"k33_d0_all.pkl","rb"))["F"]; print("   r with density numbers",[round(float(np.corrcoef(al[:,0],A_.A[:,c])[0,1]),2) for c in range(3)],"values",dict(zip([i[-4:] for i in IDS],al[:,0].round(3).tolist())))
