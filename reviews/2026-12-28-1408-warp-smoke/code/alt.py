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

from collections import Counter,defaultdict
import warnings
# ---- altlocs that are in the models
def alts(st): return {(c.name,r.seqid.num,r.name):sorted({a.altloc for a in r if a.altloc!="\0"}) for c in st[0] for r in c if any(a.altloc!="\0" for a in r)}
al=alts(rst); print("altlocs in the reference model P0110:",len(al),{f"{k[0]}{k[1]} {k[2]}":v for k,v in list(al.items())[:40]}); cnt=Counter()
for i in IDS:
    f=list((DATA/i).glob("*refined*.pdb")); f=[x for x in f if "input" not in x.name] or f; a=alts(gemmi.read_structure(str(f[0]))); cnt[len(a)]+=1
print("number of residues with altlocs in the 34 refined models",dict(cnt)); print("atoms of the reference with occupancy below 1:",sum(a[6]<.99 for a in AT),"residue names other than amino acids:",Counter(r.name for c in rst[0] for r in c if r.name not in gemmi.expand_one_letter_sequence("ACDEFGHIKLMNPQRSTVWY",gemmi.ResidueKind.AA)+["HOH"]))
# ---- maps
w2=pickle.load(open(HERE/"d1.6"/"all"/"waters.pkl","rb")); T=w2["T"]; d=np.r_[L["dref"],M["dref"]]; q4=1/d**2/4; n=len(H); sh=np.r_[L["shell"],M["shell"]+NS]; FL=pickle.load(open(DM/"k33_d0_all.pkl","rb"))["F"]; k0=dict(np.load(HERE/"d1.6"/"all"/"K00.npz")); ec=np.r_[L["ec"],M["ec"]]
def mean_high():
    w=W["high"]; return emA(w["X"],w["Ms"],w["ob"],w["kap"],w["sh"],w["bt"].copy(),A,w["lam"].copy(),4)[0][:,0]/w["g"]
zz=np.r_[FL.z/FL.gsc,mean_high()]; Rl=np.asarray(L["R0"]).real; Nu=np.c_[np.array([(sh==s)*ec for s in range(2*NS)]).T,np.r_[Rl[:,:3],hi2.nuis(M,k0)],np.r_[Rl[:,3:],np.zeros((len(M["ec"]),2))]]; pj=lambda y:y-Nu@np.linalg.lstsq(Nu,y,rcond=None)[0]
MD=pj(zz); TT=pj(T); print("average structure against the model after scaling: rms difference %.3f of rms amplitude"%np.sqrt((MD**2).mean()/(zz**2).mean()))
# sigma_A-like weight for the average map; atom-shape filter
wt=np.exp(-15*q4)*8/8; ow=gemmi.Element("C").it92; ff=sum(a*np.exp(-b*q4) for a,b in zip(ow.a,ow.b))+ow.c; flt=wt*ff/6
sg=np.linspace(.05,1/1.6,400); ds=sg[1]-sg[0]; fc_=sum(a*np.exp(-b*sg**2/4) for a,b in zip(ow.a,ow.b))+ow.c
self0=(4*np.pi*sg**2*fc_*np.exp(-20*sg**2/4)*(fc_/6*np.exp(-15*sg**2/4))).sum()*ds      # filtered height of one carbon, B 20
Y=[MD*flt]+[TT[:,c]*flt for c in range(3)]; gm=lambda v:spline_filter(gmap(v),order=3,mode="grid-wrap")
# ---- rotamers
CHI={"ARG":["N CA CB CG","CA CB CG CD","CB CG CD NE"],"LYS":["N CA CB CG","CA CB CG CD","CB CG CD CE"],"MET":["N CA CB CG","CA CB CG SD","CB CG SD CE"],"GLU":["N CA CB CG","CA CB CG CD","CB CG CD OE1"],"GLN":["N CA CB CG","CA CB CG CD","CB CG CD OE1"],"ASP":["N CA CB CG","CA CB CG OD1"],"ASN":["N CA CB CG","CA CB CG OD1"],"LEU":["N CA CB CG","CA CB CG CD1"],"ILE":["N CA CB CG1","CA CB CG1 CD1"],"VAL":["N CA CB CG1"],"SER":["N CA CB OG"],"THR":["N CA CB OG1"],"CYS":["N CA CB SG"],"PHE":["N CA CB CG","CA CB CG CD1"],"TYR":["N CA CB CG","CA CB CG CD1"],"HIS":["N CA CB CG","CA CB CG ND1"],"TRP":["N CA CB CG","CA CB CG CD1"]}
def rot(X,p,q,a): k=(q-p)/np.linalg.norm(q-p); v=X-p; return p+v*np.cos(a)+np.cross(k,v)*np.sin(a)+k*(v@k)[:,None]*(1-np.cos(a))
def dih(a,b,c,d): b0,b1,b2=a-b,c-b,d-c; b1=b1/np.linalg.norm(b1); v=b0-(b0@b1)*b1; w=b2-(b2@b1)*b1; return np.degrees(np.arctan2(np.cross(b1,v)@w,v@w))
RN={(c.name,r.seqid.num):r.name for c in rst[0] for r in c}; by=defaultdict(dict)
for i,a in enumerate(AT): by[(a[0],a[1])].setdefault(a[2],i)
Pc,Ic,_=copies(X0_); tr=cKDTree(Pc); trw=cKDTree(copies(XW)[0]); rid=np.array([hash((a[0],a[1])) for a in AT]); inb=lambda x:((x@FRC.T)-np.floor(x@FRC.T))@ORT.T; conf=[];PA=[];PM=[]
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
print("side-chain alternates tested",len(conf),"in residues",len({c[0] for c in conf}),flush=True); st_=np.r_[0,np.cumsum([len(p) for p in PA])]; PA_=np.concatenate(PA); PM_=np.concatenate(PM); cnt_=np.diff(st_)
def sc(m): a=np.add.reduceat(at(m,PA_),st_[:-1])/cnt_; b=np.add.reduceat(at(m,PM_),st_[:-1])/cnt_; mn=np.minimum.reduceat(at(m,PA_),st_[:-1]); return a,b,mn
obs=[sc(gm(y)) for y in Y]; NF=40; na=np.zeros((NF,4,len(conf)),np.float32); nb=np.zeros_like(na)
for r in range(NF):
    e=rg.choice([-1.,1.],n)
    for k,y in enumerate(Y): a,b,_=sc(gm(y*e)); na[r,k]=a; nb[r,k]=b
print("null maps done",flush=True)
sA=na.std(0); zA=obs[0][0]/sA[0]; zAn=(na[:,0]/sA[0]).max(1); lA=np.quantile(zAn,.95); ps=np.array([obs[k][0]-obs[k][1] for k in (1,2,3)]); pn=(na[:,1:]-nb[:,1:]); sp_=pn.std(0); zP=ps/sp_; lP=np.quantile(np.abs(pn/sp_).max((1,2)),.95); print("limits for searching all alternates: average map %.1f, change of population %.1f"%(lA,lP)); key=np.array(["%s%d"%c[0] for c in conf]); wat=np.array([c[6] for c in conf]); f_alt=obs[0][0]/self0; f_p=ps/(2*self0); rng=A.max(0)-A.min(0); rows=[]
for r in dict.fromkeys(key):
    i=np.where(key==r)[0]; free=i[wat[i]>1.2]; ia=i[zA[i].argmax()]; j=np.unravel_index(np.abs(zP[:,i]).argmax(),(3,len(i))); ip=i[j[1]]; c=j[0]; both=i[(zA[i]>3)]; jb=None
    if len(both): t=np.unravel_index(np.abs(zP[:,both]).argmax(),(3,len(both))); jb=(t[0],both[t[1]])
    rows.append((r,ia,ip,c,jb))
show=lambda i:"%s chi %s %s %s, moved %s, nearest modelled water %.1f A"%(conf[i][1],conf[i][2],conf[i][3],conf[i][4],"/".join(conf[i][7]),wat[i])
A1=[r for r in rows if zA[r[1]]>lA]; P1=[r for r in rows if abs(zP[r[3],r[2]])>lP]
print("\nresidues with an alternate in the average map above the limit:",len(A1),"of",len(rows)); 
for r in sorted(A1,key=lambda r:-zA[r[1]])[:40]: i=r[1]; print("   %s z %.1f occupancy about %.2f, weakest atom %.2f | %s | change of population z %s"%(r[0],zA[i],f_alt[i],obs[0][2][i]/self0,show(i),zP[:,i].round(1).tolist()))
print("\nresidues whose main and alternate positions exchange density between crystals, above the limit:",len(P1))
for r in sorted(P1,key=lambda r:-abs(zP[r[3],r[2]]))[:40]: i,c=r[2],r[3]; print("   %s comp %d z %.1f population change %.3f per unit, %.2f over all crystals (alternate %+.3f, main %+.3f) | average map there z %.1f occupancy %.2f | %s"%(r[0],c+1,zP[c,i],f_p[c,i],abs(f_p[c,i])*rng[c],obs[c+1][0][i]/self0,obs[c+1][1][i]/self0,zA[i],f_alt[i],show(i)))
B1=[r for r in rows if r[4] is not None and abs(zP[r[4][0],r[4][1]])>4 and zA[r[4][1]]>3.0]
print("\nboth at once (average above 3, change above 4; expected by chance: see null)",len(B1)); 
for r in sorted(B1,key=lambda r:-abs(zP[r[4][0],r[4][1]]))[:30]: c,i=r[4]; print("   %s comp %d change z %.1f, %.2f over all crystals | average z %.1f occupancy %.2f | %s"%(r[0],c+1,zP[c,i],abs(f_p[c,i])*rng[c],zA[i],f_alt[i],show(i)))
nn=[len({key[i] for i in np.where(((na[r,0]/sA[0])>3)&((np.abs(pn[r]/sp_)>4).any(0)))[0]}) for r in range(NF)]; print("   the same count in the null maps, mean %.2f largest %d"%(np.mean(nn),max(nn)))
for nm_,v in {"Lys102 A":"A102","Lys102 B":"B102","Ile131 A":"A131","Ile131 B":"B131","Phe156 A":"A156","Phe156 B":"B156","Phe132 A":"A132","Phe132 B":"B132"}.items():
    q=[r for r in rows if r[0]==v]
    if q: r=q[0]; print("   ",nm_,"best alternate in the average z %.1f, best exchange z %.1f"%(zA[r[1]],abs(zP[r[3],r[2]])))
pickle.dump(dict(conf=conf,zA=zA,zP=zP,f_alt=f_alt,f_p=f_p,lA=lA,lP=lP),open(HERE/"d1.6"/"all"/"alt.pkl","wb"))
