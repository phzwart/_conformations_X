"""The extra density in P0102 and P0113: how the peaks lie, how much density, and whether a flipped side chain explains it."""
import sys; sys.path.insert(0,".")
import c32; from c32 import *
from collections import Counter,defaultdict
from scipy.ndimage import map_coordinates,maximum_filter,spline_filter
Q=pickle.load(open(DA/"two.pkl","rb")); R=Q["R"]["movement"]; rg=np.random.default_rng(0); L=prep(); M=hi2.high(); H=np.r_[L["hkl"],M["hkl"]].astype(np.int32); cen=np.r_[L["cen"],M["cen"]]; fs=np.r_[np.sqrt(L["eps"]*L["Sig"]),np.sqrt(M["eps"]*M["Sig"])]; ph=np.r_[L["phase"],M["phase"]]; d=np.r_[L["dref"],M["dref"]]; q4=1/d**2/4
gm=lambda v:np.array(gemmi.ComplexAsuData(CELL,SG,H,(v*np.where(cen,1.,2.)*fs*ph).astype(np.complex64)).transform_f_phi_to_map(sample_rate=3.5),copy=True)
at=lambda m,x:map_coordinates(m,(((x@FRC.T)%1)*np.array(m.shape)).T,order=3,mode="grid-wrap",prefilter=False); sp3=lambda m:spline_filter(m,order=3,mode="grid-wrap")
av=R[:,TWO].mean(1); m=gm(av); s=m.std(); ms=sp3(m); each=[sp3(gm(R[:,n])) for n in range(N)]; Pc,Ic,Oc=copies(X0_); tr=cKDTree(Pc); Wc,Iw,_=copies(XW); trw=cKDTree(Wc); SH=np.array(m.shape)
sg=np.linspace(.05,1/1.6,400); ow=gemmi.Element("O").it92; f0=sum(a*np.exp(-b*sg**2/4) for a,b in zip(ow.a,ow.b))+ow.c; hw=(4*np.pi*sg**2*f0*np.exp(-28*sg**2/4)).sum()*(sg[1]-sg[0]); print("height of a full water with B 28 at 1.6 A: %.2f e/A3; sd of the map %.3f"%(hw,s))
inb=lambda x:((x@FRC.T)-np.floor(x@FRC.T))@ORT.T
P=[p for p in Q["pk"] if p[1]>0]
def images(x): f=x@FRC.T; return np.array([((np.array(g.rot)/24)@f+np.array(g.tran)/24+np.array(t)-1)@ORT.T for g in GO for t in np.ndindex(3,3,3)])
x0=[p[0] for p in P if any(k[0].startswith("A107 CG") for k in p[3][:1])][0]; cl=[x0]
for p in P: im=images(p[0]); k=np.linalg.norm(im-x0,axis=1).argmin(); print("  peak %+.1f sd %.2f of a water, %.1f A from the A107 peak, near %s, HOH %d at %.1f"%(p[1],p[2]/hw,np.linalg.norm(im[k]-x0),p[3],p[5],p[4]))
print("everything above 3.5 sd within 7 A of the peak by A107, and by A80")
a=np.argwhere((abs(m)==maximum_filter(abs(m),5,mode="wrap"))&(abs(m)>3.5*s)); X=(a/SH)@ORT.T; V=(m/s)[tuple(a.T)]
for nm_,c0 in (("A107",x0),("A80",[p[0] for p in P if p[3][0][0].startswith("A80")][0])):
    seen=[]
    for x,v in zip(X,V):
        im=x+np.array([np.array(t)-1 for t in np.ndindex(3,3,3)])@ORT.T; k=np.linalg.norm(im-c0,axis=1).argmin(); r=np.linalg.norm(im[k]-c0)
        if r<7: y=inb(im[k]); dd,ii=tr.query(y,k=1); dw,iw=trw.query(y); e=np.array([at(q,y[None])[0]/q.std() for q in each]); seen.append((r,v,"%s%d %s"%(AT[Ic[ii]][0],AT[Ic[ii]][1],AT[Ic[ii]][2]),Oc[ii],dd,int(WAT[Iw[iw]][1]),dw,e[TWO].round(1).tolist(),e[K32].min(),e[K32].max()))
    print(nm_); [print("   %.1f A off, %+.1f sd (%.2f of a water) | %s copy %d %.1f A | HOH %d %.1f A | the two %s, the 32 %+.1f to %+.1f"%(q[0],q[1],q[1]*s/hw,*q[2:])) for q in sorted(seen)]
# neighbours of the pocket, molecule by molecule
dd=tr.query_ball_point(inb(x0),6.); print("atoms within 6 A of the A107 peak",Counter(("%s%d"%(AT[Ic[i]][0],AT[Ic[i]][1]),"copy %d"%Oc[i]) for i in dd).most_common()); 
wn=[i for i in trw.query_ball_point(inb(x0),6.)]; print("waters there",[int(WAT[Iw[i]][1]) for i in wn])
# ---- rotamers
CHI={"ARG":["N CA CB CG","CA CB CG CD","CB CG CD NE"],"LYS":["N CA CB CG","CA CB CG CD","CB CG CD CE"],"MET":["N CA CB CG","CA CB CG SD","CB CG SD CE"],"GLU":["N CA CB CG","CA CB CG CD","CB CG CD OE1"],"GLN":["N CA CB CG","CA CB CG CD","CB CG CD OE1"],"ASP":["N CA CB CG","CA CB CG OD1"],"ASN":["N CA CB CG","CA CB CG OD1"],"LEU":["N CA CB CG","CA CB CG CD1"],"ILE":["N CA CB CG1","CA CB CG1 CD1"],"VAL":["N CA CB CG1"],"SER":["N CA CB OG"],"THR":["N CA CB OG1"],"CYS":["N CA CB SG"],"PHE":["N CA CB CG","CA CB CG CD1"],"TYR":["N CA CB CG","CA CB CG CD1"],"HIS":["N CA CB CG","CA CB CG ND1"],"TRP":["N CA CB CG","CA CB CG CD1"]}
def rot(X,p,q,a): k=(q-p)/np.linalg.norm(q-p); v=X-p; return p+v*np.cos(a)+np.cross(k,v)*np.sin(a)+k*(v@k)[:,None]*(1-np.cos(a))
def dih(a,b,c,d): b0,b1,b2=a-b,c-b,d-c; b1=b1/np.linalg.norm(b1); v=b0-(b0@b1)*b1; w=b2-(b2@b1)*b1; return np.degrees(np.arctan2(np.cross(b1,v)@w,v@w))
RN={(c.name,r.seqid.num):r.name for c in rst[0] for r in c}; by=defaultdict(dict)
for i,a in enumerate(AT): by[(a[0],a[1])].setdefault(a[2],i)
rid=np.array([hash((a[0],a[1])) for a in AT]); inb=lambda x:((x@FRC.T)-np.floor(x@FRC.T))@ORT.T; conf=[];PA=[];PM=[]
for r,at_ in by.items():
    rn=RN.get(r); ch=[c.split() for c in CHI.get(rn,[])]
    if not ch or not all(x in at_ for c in ch for x in c): continue
    nm=[x for x in at_ if x not in ("N","CA","C","O","CB","OXT")]; allx=np.array([AT[at_[x]][4] for x in at_]); ix={x:i for i,x in enumerate(at_)}; cur=[dih(*[allx[ix[x]] for x in c]) for c in ch]; g1=[-75,-60,-45,45,60,75,165,180,195]; g2=range(-180,180,30); g3=[-60,60,180] if rn in ("ARG","LYS","MET") else [-60,0,60,120]
    down={0:[x for x in nm],1:[x for x in nm if x not in ("CG","CG1","CG2","OG1","OG","SG") or (rn=="XXX")],2:[x for x in nm if x not in ("CG","CD") or (rn=="MET" and x=="CD")]}
    if rn=="MET": down[2]=["CE"]
    if rn in ("GLU","GLN"): down[2]=[x for x in nm if x.startswith(("OE","NE"))]
    for a in g1:
        X1=allx.copy(); m=[ix[x] for x in down[0]]; X1[m]=rot(X1[m],X1[ix["CA"]],X1[ix["CB"]],np.radians(a-cur[0]))
        for b_ in (g2 if len(ch)>1 else [None]):
            X2=X1.copy()
            if b_ is not None: m=[ix[x] for x in down[1]]; p,q=ch[1][1],ch[1][2]; X2[m]=rot(X2[m],X2[ix[p]],X2[ix[q]],np.radians(b_-cur[1]))
            for c_ in (g3 if len(ch)>2 else [None]):
                X3=X2.copy()
                if c_ is not None: m=[ix[x] for x in down[2]]; p,q=ch[2][1],ch[2][2]; X3[m]=rot(X3[m],X3[ix[p]],X3[ix[q]],np.radians(c_-cur[2]))
                own=np.array([AT[at_[x]][4] for x in at_]); mv=[ix[x] for x in nm if np.linalg.norm(own-X3[ix[x]],axis=1).min()>1.1]
                if not mv: continue
                x=inb(X3[mv]); dd_,jj=tr.query(x,k=12); ot=rid[Ic[jj]]!=hash(r); 
                if (np.where(ot,dd_,9).min(1)<2.6).any(): continue
                conf.append((r,rn,a,b_,c_,len(mv),float(trw.query(x)[0].min()),[list(at_)[i] for i in mv])); PA.append(X3[mv]); PM.append(own[mv])

print("\nalternates",len(conf)); st_=np.r_[0,np.cumsum([len(p) for p in PA])]; PA_=np.concatenate(PA); PM_=np.concatenate(PM); cn=np.diff(st_)
ff=sum(a*np.exp(-b*q4) for a,b in zip(gemmi.Element("C").it92.a,gemmi.Element("C").it92.b))+gemmi.Element("C").it92.c; flt=np.exp(-15*q4)*ff/6
fc_=sum(a*np.exp(-b*sg**2/4) for a,b in zip(gemmi.Element("C").it92.a,gemmi.Element("C").it92.b))+gemmi.Element("C").it92.c; h1=(4*np.pi*sg**2*fc_*np.exp(-20*sg**2/4)*fc_/6*np.exp(-15*sg**2/4)).sum()*(sg[1]-sg[0])
def sc(v): q=sp3(gm(v*flt)); return np.add.reduceat(at(q,PA_),st_[:-1])/cn,np.add.reduceat(at(q,PM_),st_[:-1])/cn
o=sc(av); nl=[sc(av*rg.choice([-1.,1.],len(av))) for _ in range(40)]; sa=np.std([q[0] for q in nl],0); sx=np.std([q[0]-q[1] for q in nl],0); zA=o[0]/sa; zx=(o[0]-o[1])/sx; lA=np.quantile([(q[0]/sa).max() for q in nl],.95); lx=np.quantile([abs((q[0]-q[1])/sx).max() for q in nl],.95); key=np.array(["%s%d"%c[0] for c in conf]); print("limits: density at the alternate %.1f, exchange %.1f"%(lA,lx))
for r in sorted(set(key),key=lambda r:-zx[key==r].max())[:12]: i=np.where(key==r)[0]; j=i[zx[i].argmax()]; w_=[sc(R[:,n]) for n in ()]; print("   %s exchange z %.1f (alternate z %.1f, %.2f; main %.2f of the atoms) %s chi %s %s %s moved %s, water at %.1f A"%(r,zx[j],zA[j],o[0][j]/h1,o[1][j]/h1,conf[j][1],*conf[j][2:5],"/".join(conf[j][7]),conf[j][6]))
for r in ("A107","A3","A4","A5","A105","A106","A150","A80"):
    i=np.where(key==r)[0]
    if len(i): print("     best for",r,"exchange z %.1f, alternate z %.1f"%(zx[i].max(),zA[i].max()))
