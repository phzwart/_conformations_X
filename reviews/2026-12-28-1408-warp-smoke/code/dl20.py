import urllib.request,struct,time,zlib,os,pickle,json
U="https://zenodo.org/api/records/6974665/files/mac1_pandda.zip/content"; E=pickle.load(open("zenodo_index.pkl","rb")); sel=json.load(open("lowocc/nohit.json"))
def get(a,b):
    for t in range(15):
        try:
            x=urllib.request.urlopen(urllib.request.Request(U,headers={"Range":"bytes=%d-%d"%(a,b-1)}),timeout=20).read()
            if len(x)==b-a: return x
        except Exception as e: time.sleep(2)
    raise SystemExit("no luck")
for s in sel:
    for k in [k for k in E if k.startswith(s+"/") and k.endswith(("_original.mtz","_dimple_refined.pdb"))]:
        t="lowocc/"+k
        if os.path.exists(t): continue
        m,cs,us,ho=E[k]; h=get(ho,ho+30); a,c=struct.unpack("<HH",h[26:30]); raw=get(ho+30+a+c,ho+30+a+c+cs); d=raw if m==0 else zlib.decompress(raw,-15); assert len(d)==us; os.makedirs("lowocc/"+s,exist_ok=True); open(t+".part","wb").write(d); os.rename(t+".part",t)
    print("have",s,flush=True)
print("DONE")
