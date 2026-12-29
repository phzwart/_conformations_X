"""Every phenix_refined model in the archive, by byte range, for its built alternates."""
import urllib.request,struct,time,zlib,os,pickle,sys
W=os.path.dirname(os.path.abspath(__file__))+"/"
U="https://zenodo.org/api/records/6974665/files/mac1_pandda.zip/content"
E=pickle.load(open(W+"zenodo_index.pkl","rb"))
OUT=W+"refined/"; os.makedirs(OUT,exist_ok=True)
def get(a,b):
    for t in range(14):
        try:
            x=urllib.request.urlopen(urllib.request.Request(U,headers={"Range":"bytes=%d-%d"%(a,b-1)}),timeout=30).read()
            if len(x)==b-a: return x
        except Exception: time.sleep(2+t)
    return None
ks=sorted(k for k in E if k.endswith("_phenix_refined.pdb"))
print(len(ks),"refined models in the archive",flush=True)
for i,k in enumerate(ks):
    s=k.split("/")[0]; p=OUT+s+".pdb"
    if os.path.exists(p) and os.path.getsize(p)>50000: continue
    m,cs,us,ho=E[k]; h=get(ho,ho+30)
    if h is None: print("  no header",s,flush=True); continue
    a,c=struct.unpack("<HH",h[26:30]); raw=get(ho+30+a+c,ho+30+a+c+cs)
    if raw is None: print("  no body",s,flush=True); continue
    try: d=raw if m==0 else zlib.decompress(raw,-15)
    except Exception as e: print("  bad",s,e,flush=True); continue
    open(p,"wb").write(d)
    if i%15==0: print("  %d/%d %s"%(i,len(ks),s),flush=True)
n=len([f for f in os.listdir(OUT) if f.endswith(".pdb")]); print("have",n,"models",flush=True)
