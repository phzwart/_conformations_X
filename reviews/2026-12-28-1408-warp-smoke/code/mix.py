"""Mixed series: 34 DMSO natives, 8 crystals with a modelled ligand, 20 soaked crystals PanDDA called empty.
One displacement model (rigid, stretch, warp, molecule B, B fields) shared by every crystal; density components split per cluster.
The reflection list and the Wilson scale stay those of the 34 natives, so every number is comparable with the native-only series."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import mw,bf,lr,iw,mac
from mw import *
import json
H_=mac.HERE; IDS_MIX=json.loads((H_/"ids_mix.json").read_text()); NAT=IDS_MIX[:34]; LIG=IDS_MIX[34:42]; SOAK=IDS_MIX[42:]; NM=len(IDS_MIX)
for d in IDS_MIX[34:]:                      # the new crystals, in the frame of the 34
    for a,b in ((H_/"lowocc"/d,mac.DATA/d),(H_/"lowocc"/"lo"/"stage1"/(d+".npz"),mac.OUT/"stage1"/(d+".npz"))):
        if not b.exists():
            try: os.symlink(a,b)
            except FileExistsError: pass
mac.IDS[:]=IDS_MIX
for m in (mac,iw,lr,bf,mw): m.N=NM
DX=OUT/"mix"; DX.mkdir(exist_ok=True); DB_=mw.DB
GRP=np.array(["native"]*34+["ligand"]*8+["soaked"]*20)
def prepmix():
    """the 34-crystal matrix with the 28 new crystals added as columns; reflection list, Wilson scale, model and phases unchanged"""
    f=DX/"M.pkl"
    if f.exists(): return pickle.load(open(f,"rb"))
    M=prep(); ix={tuple(h):i for i,h in enumerate(M["hkl"].tolist())}; n=len(M["ec"]); den=M["eps"]*M["Sig"]; Z=[M["Zo"]]; S=[M["sZ"]]; O=[M["obs"]]
    for d in IDS_MIX[34:]:
        z=np.load(OUT/"stage1"/(d+".npz")); q=np.array([ix.get(tuple(h),-1) for h in z["hkl"].tolist()]); k=q>=0; G=np.asarray(z["G"],float)
        a=np.zeros(n); b=np.ones(n); o=np.zeros(n,bool); Ia=z["I"]/G**2; sIa=z["sI"]/G**2
        a[q[k]]=Ia[k]/den[q[k]]; b[q[k]]=np.maximum(sIa[k]/den[q[k]],1e-6); o[q[k]]=True; Z.append(a[:,None]); S.append(b[:,None]); O.append(o[:,None])
        print("  added",d,"share of the reflections of the native set %.3f"%o.mean(),flush=True)
    M["Zo"]=np.concatenate(Z,1); M["sZ"]=np.concatenate(S,1); M["obs"]=np.concatenate(O,1); M["U"]=np.zeros((n,NM),complex)
    pickle.dump(M,open(f,"wb"),protocol=4); return M
def cols(n):
    """derivative columns of one crystal, on the unchanged reflection list"""
    lr.jacw((n,[0])); old=bf.DD; bf.DD=DB_
    try: bf.bjac((n,[0]))
    finally: bf.DD=old
    print("columns",n,IDS_MIX[n],flush=True)
if __name__=="__main__":
    from multiprocessing import get_context
    t0=time.time()
    if sys.argv[1]=="cols":
        todo=[n for n in range(34,NM) if not ((OUT/"lr"/("J0_%02d.npy"%n)).exists() and (DB_/("JB0_%02d.npy"%n)).exists())]
        print("derivative columns for",len(todo),"crystals",flush=True)
        with get_context("spawn").Pool(2) as p:
            for _ in p.imap(cols,todo,chunksize=1): pass
    if sys.argv[1] in ("cols","matrix"): M=prepmix(); print("matrix",M["Zo"].shape,"observed share per group",{g:round(float(M["obs"][:,GRP==g].mean()),3) for g in ("native","ligand","soaked")},flush=True)
    print("DONE %.0fs"%(time.time()-t0))
