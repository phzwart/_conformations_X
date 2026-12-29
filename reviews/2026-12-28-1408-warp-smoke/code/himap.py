"""Density components with all data to 1.6 A: where the power sits, and the faulty shell of one split."""
import sys; sys.path.insert(0,".")
import hi2; from hi2 import *
M=high(); L=prep(); P=[pickle.load(open(DM/("k33_d0_%d.pkl"%k),"rb")) for k in range(6)]; Q=[pickle.load(open(DH/("t%d.pkl"%k),"rb")) for k in range(6)]
# summary with shell 1.74-1.69 A of split 3 left out
def g(a,b):
    o=[]
    for k,p in enumerate(Q):
        s=np.array([x for x in range(NS) if not (k==3 and x==7)])
        for i in p["te"]: E=p["res"][i]["E"]; o.append((E[a][0]-E[b][0])[s].mean())
    o=np.array(o); return "mean %.4f median %.4f improved %d/34"%(o.mean(),np.median(o),(o>0).sum())
for a,b in (("no density, last fit","scale and B"),("density","no density, last fit"),("density","B field"),("density","scale and B"),("density shuffled 0","no density, last fit"),("density shuffled 1","no density, last fit")): print(a,"over",b,g(a,b))
z,T=Q[3]["z"],Q[3]["T"]; s=M["shell"]==7; print("split 3, shell 8: smallest z",np.sort(np.abs(z[s]))[:3],"largest component values",np.sort(np.abs(T[s]).max(1))[-4:],"component variance by shell",Q[3]["lam"].sum(1).round(6).tolist())
H=np.r_[L["hkl"],M["hkl"]].astype(np.int32); cen=np.r_[L["cen"],M["cen"]]; n=len(H); amp=np.r_[np.sqrt(L["eps"]*L["Sig"]),np.sqrt(M["eps"]*M["Sig"])]; ph=np.r_[L["phase"],M["phase"]]; d=np.r_[L["dref"],M["dref"]]; dbl=np.where(cen,1.,2.)
def gr(v,w=None): return np.array(gemmi.ComplexAsuData(CELL,SG,H,(v*dbl*ph*(amp if w is None else w)).astype(np.complex64)).transform_f_phi_to_map(sample_rate=2.5),copy=True)
SH=gr(np.ones(n)).shape; Pp=copies(X0_)[0]; I=copies(X0_)[1]; G=np.stack(np.meshgrid(*[np.arange(a)/a for a in SH],indexing="ij"),-1).reshape(-1,3)@ORT.T; dp,ip=cKDTree(Pp).query(G); dw=cKDTree(copies(XW)[0]).query(G)[0]; reg={"protein":dp<1.2,"waters":(dw<1.2)&(dp>=1.6),"bulk":(dp>=3.5)&(dw>=1.4)}
def pw(v,w=None): m=gr(v,w).ravel()**2; m/=m.mean(); return {a:round(float(m[k].mean()),2) for a,k in reg.items()},m
rg=np.random.default_rng(0); print("noise, power in",pw(rg.normal(size=n))[0]); u=np.conj(ph)/amp; q4=1/d**2/4; hf=H.astype(float); FF={e:sum(a*np.exp(-b*q4) for a,b in zip(gemmi.Element(e).it92.a,gemmi.Element(e).it92.b))+gemmi.Element(e).it92.c for e in {a[3] for a in AT}}
def shift():
    o=np.zeros(n); fr=X0_@FRC.T; c=rg.normal(size=(NA,3))
    for R in GO:
        hR=hf@(np.array(R.rot)/24); t=np.exp(2j*np.pi*(hf@(np.array(R.tran)/24)))
        for i0 in range(0,NA,300):
            i=np.arange(i0,min(NA,i0+300)); e=np.exp(2j*np.pi*(hR@fr[i].T))*np.array([FF[AT[k][3]]*np.exp(-AT[k][5]*q4)*AT[k][6] for k in i]).T; o+=((e*(2j*np.pi*((hR@FRC)@c[i].T))).sum(1)*t*u).real
    return o
print("every atom shifts by itself, power in",pw(shift())[0]); ang=np.array([AT[k][5] for k in range(NA)])
Pn=rg.normal(size=n)
for k in (0,1,2,4,5):
    F=P[k]["F"]; T=np.r_[F.T/F.gsc[:,None],Q[k]["T"]/Q[k]["g"][:,None]]
    for c in range(3): r,m=pw(T[:,c]); hi=pw(np.r_[0*F.T[:,c],Q[k]["T"][:,c]])[0]; print("split",k,"component",c+1,"to 1.6 A",r,"| unseen data alone",hi)
F=P[0]["F"]; T=np.r_[F.T/F.gsc[:,None],Q[0]["T"]/Q[0]["g"][:,None]]; m=sum(gr(T[:,c]).ravel()**2 for c in range(3)); m/=m.mean(); nz=np.array([sum(gr(rg.normal(size=n)*np.sqrt((T[:,c]**2).mean())).ravel()**2 for c in range(3)) for _ in range(12)]); nz/=nz.mean(1,keepdims=True)
key=[(a[0],a[1]) for a in AT]; res=list(dict.fromkeys(key)); ri={r:i for i,r in enumerate(res)}; ar=np.array([ri[x] for x in key]); k=dp<1.2; lab=ar[I[ip[k]]]; av=lambda x:np.bincount(lab,x[k],len(res))/np.maximum(np.bincount(lab,minlength=len(res)),1); v=av(m); rv=np.array([av(x) for x in nz]); Z=(v-rv.mean(0))/rv.std(0).mean(); o=np.argsort(-Z); lim=((rv-rv.mean(0))/rv.std(0).mean()).max(1).max(); print("residues, power against noise of the same size: highest",[(res[i][0]+str(res[i][1]),round(float(v[i]),2),round(float(Z[i]),1)) for i in o[:16]],"largest in 12 noise maps z %.1f"%lim,"number above",int((Z>lim).sum()),"in B",int(sum(res[i][0]=="B" for i in np.where(Z>lim)[0])))
