"""Fetch the 34 deposited refined models and data from Zenodo 6974665; R values, free sets, spread of the models.
Cells as run, in order; later cells use names set by earlier ones."""

import os, io, json, zipfile, urllib.request, concurrent.futures as cf, numpy as np, pandas as pd, gemmi, re
W=os.environ["CS_WORKDIR"]+"/.cache/mac1"; os.makedirs(W,exist_ok=True)
URL="https://zenodo.org/records/6974665/files/mac1_pandda.zip?download=1"
class R(io.RawIOBase):
    def __init__(s,u):
        s.u=u; s.p=0; r=urllib.request.urlopen(urllib.request.Request(u,headers={"Range":"bytes=0-0"}),timeout=60); s.n=int(r.headers["Content-Range"].split("/")[1])
    def seekable(s): return True
    def readable(s): return True
    def tell(s): return s.p
    def seek(s,o,w=0): s.p=o if w==0 else s.p+o if w==1 else s.n+o; return s.p
    def readinto(s,b):
        if s.p>=s.n or not len(b): return 0
        e=min(s.p+len(b),s.n)-1
        for k in range(4):
            try: d=urllib.request.urlopen(urllib.request.Request(s.u,headers={"Range":f"bytes={s.p}-{e}"}),timeout=120).read(); break
            except Exception:
                if k==3: raise
        b[:len(d)]=d; s.p+=len(d); return len(d)
nums="0067 0068 0070 0071 0072 0073 0074 0075 0076 0077 0078 0079 0080 0083 0084 0085 0086 0087 0088 0091 0092 0096 0097 0098 0099 0100 0101 0102 0103 0107 0108 0110 0111 0113".split()
IDS=["UCSF-P"+n for n in nums]
def grab(d):
    todo=("_original.mtz","_dimple_refined.mtz","_dimple_refined.pdb"); z=zipfile.ZipFile(io.BufferedReader(R(URL),1<<20)); o=0
    for s in todo:
        p=f"{W}/{d}{s}"; n=z.getinfo(f"{d}/{d}{s}").file_size
        if not (os.path.exists(p) and os.path.getsize(p)==n): open(p,"wb").write(z.read(f"{d}/{d}{s}"))
        o+=n
    return o
with cf.ThreadPoolExecutor(6) as ex: G=list(ex.map(grab,IDS))
z=zipfile.ZipFile(io.BufferedReader(R(URL),1<<20)); open(W+"/input_P0110.pdb","wb").write(z.read("UCSF-P0110/UCSF-P0110_phenix_refined_dimple-input.pdb"))
print(len(G),"crystals",sum(G)/1e6,"MB")
t=open(f"{W}/UCSF-P0075_dimple_refined.pdb").read().splitlines()
print("\n".join(l for l in t if l.startswith(("REMARK","CRYST","HEADER","TITLE")))[:5000])
for s in ("_original.mtz","_dimple_refined.mtz"):
    m=gemmi.read_mtz_file(f"{W}/UCSF-P0075{s}"); print(s,m.spacegroup.hm,m.nreflections,m.resolution_high(),m.column_labels()); print([h for h in m.history][:12])


# ---- next cell

t=open(f"{W}/UCSF-P0075_dimple_refined.pdb").read().splitlines()
print("\n".join(l for l in t if l.startswith(("REMARK","CRYST","HEADER","TITLE")))[:3800])
rows=[];FL={};CO={}
for d in IDS:
    t=open(f"{W}/{d}_dimple_refined.pdb").read()
    g=lambda k:(lambda m: float(m.group(1)) if m else np.nan)(re.search(k+r"\s*:\s*([\d.]+)",t))
    mo=gemmi.read_mtz_file(f"{W}/{d}_original.mtz"); mr=gemmi.read_mtz_file(f"{W}/{d}_dimple_refined.mtz")
    L=mr.column_labels(); A=np.array(mr.array); 
    fl=[l for l in L if "free" in l.lower()]; fo=[l for l in mo.column_labels() if "free" in l.lower()]
    c=lambda n:A[:,L.index(n)]
    if d==IDS[0]: print(mo.column_labels(),mo.nreflections,mo.resolution_high()); print(L,mr.nreflections,mr.resolution_high()); print(mr.history[:8])
    f=c(fl[0]); FL[d]=dict(zip(map(tuple,A[:,:3].astype(int).tolist()),f))
    r=dict(id=d,a=mo.cell.a,c=mo.cell.c,dmin=g("RESOLUTION RANGE HIGH \(ANGSTROMS\)"),R_work=g(r"R VALUE\s+\(WORKING SET\)"),R_free=g(r"FREE R VALUE"),free_pct=g(r"FREE R VALUE TEST SET SIZE\s+\(%\)"),n_free=g(r"FREE R VALUE TEST SET COUNT"),bond_rms=g("dummy"),orig_free=bool(fo))
    if "FP" in L or "F" in L:
        F=c("FP" if "FP" in L else "F"); fc=[l for l in L if l in("FC_ALL_LS","FC_ALL","FC")]; 
        for w in fc:
            C=c(w); k=np.isfinite(F)&np.isfinite(C); 
            for nm,s in(("w",k&(f!=0)),("f",k&(f==0))): r[f"{w}_{nm}"]=np.abs(F[s]-C[s]).sum()/F[s].sum()
    rows.append(r)
T=pd.DataFrame(rows); pd.set_option("display.width",220,"display.max_columns",30); print(T.round(4).to_string())
base=FL[IDS[0]]
ag=[]
for d in IDS:
    k=[h for h in base if h in FL[d]]; x=np.array([base[h]==0 for h in k]); y=np.array([FL[d][h]==0 for h in k]); ag.append((d[-4:],round((x==y).mean(),4),round((x&y).sum()/max(x.sum(),1),4)))
print(ag)


# ---- next cell

def load(p):
    s=gemmi.read_structure(p); o={}
    for ch in s[0]:
        if ch.name not in "AB": continue
        for r in ch:
            if not gemmi.find_tabulated_residue(r.name).is_amino_acid(): continue
            for a in r:
                if a.element.name!="H" and a.altloc in("\0","A"): o[(ch.name,r.seqid.num,a.name)]=(a.pos.tolist(),a.b_iso)
    return o
M_={d:load(f"{W}/{d}_dimple_refined.pdb") for d in IDS}; keys=[k for k in M_[IDS[0]] if all(k in M_[d] for d in IDS)]
def spread(ch,bb):
    k=[q for q in keys if q[0]==ch and (q[2] in("N","CA","C","O") if bb==1 else q[2]=="CA" if bb==2 else True)]
    X=np.array([[M_[d][q][0] for q in k] for d in IDS]); ref=X.mean(0)
    for _ in range(8):
        Y=[]
        for x in X:
            a=x-x.mean(0); b=ref-ref.mean(0); u,_,v=np.linalg.svd(a.T@b); D=np.diag([1,1,np.sign(np.linalg.det(u@v))]); Y.append(a@(u@D@v))
        Y=np.array(Y); ref=Y.mean(0)
    return k,Y-Y.mean(0)
cvals=T.c.values
from scipy.stats import spearmanr
rng=np.random.default_rng(0)
for ch in "AB":
    for nm,bb in(("CA",2),("backbone",1),("all atoms",0)):
        k,D=spread(ch,bb); s=np.linalg.svd(D.reshape(34,-1),full_matrices=False); f=s[1]**2/(s[1]**2).sum()
        nul=[]
        for _ in range(100):
            Z=D.reshape(34,-1,3).copy()
            for i in range(Z.shape[1]): Z[:,i]=Z[rng.permutation(34),i]
            q=np.linalg.svd(Z.reshape(34,-1),compute_uv=False)**2; nul.append(q[0]/q.sum())
        u=s[0]*s[1]; z=u/u.std(0)
        amp=np.sqrt((D**2).sum(2)); dev=amp.mean(1); out=np.argsort(-np.sqrt((D**2).sum(2).mean(1)))[:4]
        print(ch,nm,len(k),"rms spread per atom %.4f A, median atom %.4f"%(np.sqrt((D**2).sum(2).mean()),np.median(np.sqrt((D**2).sum(2).mean(0)))),"PC shares",f[:4].round(3),"shuffled PC1 95%% %.3f"%np.quantile(nul,.95),"r(c) PC1-3",[round(spearmanr(u[:,i],cvals)[0],2) for i in range(3)],"far out",[(IDS[i][-4:],round(float(np.sqrt((D[i]**2).sum(1).mean())),3)) for i in out],"P0102/P0113 z PC1-3",z[IDS.index('UCSF-P0102'),:3].round(1),z[IDS.index('UCSF-P0113'),:3].round(1))
print(T[["R_work","R_free"]].describe().round(4)); print("gap",(T.R_free-T.R_work).describe().round(4).to_dict())
for k in("R_work","R_free"): print(k,"vs c",spearmanr(T[k],T.c)[0].round(2))
print("\n".join(l for l in open(W+"/input_P0110.pdb").read().splitlines() if l.startswith("REMARK") and re.search("R VALUE|FREE|PROGRAM|RESOLUTION RANGE|refinement|strategy",l))[:1800])
fr=[np.array([h for h in FL[d] if FL[d][h]==0]) for d in IDS]; u=set.union(*[set(map(tuple,x.tolist())) for x in fr]); nn=[h for h in u if any(h in FL[d] and FL[d][h]!=0 for d in IDS)]; print("free reflections in any",len(u),"free in one but working in another",len(nn))
os.makedirs("results",exist_ok=True) if False else None
T[["id","a","c","dmin","R_work","R_free","free_pct","n_free"]].rename(columns={"id":"crystal","dmin":"d_min_A","a":"cell_a_A","c":"cell_c_A","free_pct":"free_percent"}).to_csv("mac1_dmso_deposited_R.csv",index=False); print(os.path.abspath("mac1_dmso_deposited_R.csv"))

