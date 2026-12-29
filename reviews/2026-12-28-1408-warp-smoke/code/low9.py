"""P1833 and P1968: is the feature theirs, or is that pocket noisy in every crystal? Null = the other 18 PanDDA-negative crystals, which carry other compounds, each scaled by its own base level."""
import sys; sys.path.insert(0,".")
import low1; from low1 import *
from scipy.ndimage import gaussian_filter
B=base(); O=pickle.load(open(LO/"nohit.pkl","rb")); sel=[d for d in json.load(open(LO/"nohit.json")) if d in O]; S0,_=pickle.load(open(LO/"stein.pkl","rb")); f_=np.where(cen,1.,.5); nm=[i[-4:] for i in IDS[:34]]; HITS=["1908","2385","0604","2074","1864","1913","1936","0577"]
S={x:{k:v*f_ for k,v in q.items()} for x,q in S0.items()}; S.update({d[-4:]:{k:v*f_ for k,v in O[d]["S"].items()} for d in sel}); NEW=[d[-4:] for d in sel]
own=pickle.load(open(LO/"own.pkl","rb")); mp={x:gm(S[x]["movement"],2.5).astype(np.float32) for x in S}; rm={x:float(m.std()) for x,m in mp.items()}; r0=np.median([rm[q] for q in nm if q not in ("0102","0113")])
SH=mp["0067"].shape; vox=np.array([CELL.a,CELL.b,CELL.c])/SH; G_=np.stack(np.meshgrid(*[np.arange(a)/a for a in SH],indexing="ij"),-1).reshape(-1,3)@ORT.T; free=trp.query(G_)[0].reshape(SH)>1.8
A=np.array([gaussian_filter(mp[y],1./vox,mode="wrap")/rm[y] for y in nm]); mu,sd=A.mean(0),A.std(0,ddof=1); fl=np.median(sd[free])*.7
Z={x:np.where(free,(gaussian_filter(mp[x],1./vox,mode="wrap")/rm[x]-mu)/np.maximum(sd,fl),-99) for x in NEW+HITS}
nul=[]
for i in range(34): k=np.arange(34)!=i; nul.append(float((np.where(free,(A[i]-A[k].mean(0))/np.maximum(A[k].std(0,ddof=1),fl),-99)).max()))
print("limit from the 34 DMSO crystals %.1f"%max(nul))
for k,v in sorted(own.items(),key=lambda q:-q[1]["z"]):
    x=k[0]; lt=cKDTree(copies(v["x"])[0]); dd=lt.query(G_)[0].reshape(SH); here=(dd<1.5)&free; o=np.array([float(Z[y][here].max()) for y in NEW if y!=x]); h=np.array([float(Z[y][here].max()) for y in HITS])
    print("P%s at the pose of %s %s: this crystal %.1f | other 18 PanDDA-negative crystals at the same place: median %.1f, largest %.1f (%s) | the 8 ligand crystals there %.1f to %.1f | its own blind maximum anywhere %.1f"%(x,k[1],k[2],Z[x][here].max(),np.median(o),o.max(),[y for y in NEW if y!=x][int(o.argmax())],h.min(),h.max(),Z[x].max()))
# where do the compounds of these crystals bind, relative to the adenosine site
ad=np.array([a[4] for a in AT if a[0]=="A" and a[1] in (22,23,38,40,48,49,125,126,129,130,154,155,156,157)]); T=cKDTree(copies(ad)[0])
for k,v in own.items(): print("   pose of %s %s lies %.1f A from the adenosine site of molecule A"%(k[1],k[2],T.query(inb(v["x"]))[0].min()))
print("DONE")
