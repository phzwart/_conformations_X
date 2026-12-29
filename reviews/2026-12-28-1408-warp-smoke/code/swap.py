"""Does any ligand modelled in the same deposit sit where P0102 and P0113 have extra density?"""
import sys,io,re,zipfile,urllib.request,collections; sys.path.insert(0,".")
import c32; from c32 import *
Q=pickle.load(open(DA/"two.pkl","rb")); pk=[p for p in Q["pk"] if p[1]>0]
b=urllib.request.urlopen("https://zenodo.org/records/6974665/files/mac1_ligand-bound_states.zip?download=1",timeout=600).read(); z=zipfile.ZipFile(io.BytesIO(b)); names=[n for n in z.namelist() if n.endswith(".pdb") and not n.startswith("__")]; print("files",len(names),names[:3])
STD=set(gemmi.expand_one_letter_sequence("ACDEFGHIKLMNPQRSTVWY",gemmi.ResidueKind.AA))|{"HOH"}; rows=[]; other=collections.Counter(); rm=[]
Pim=[]
for j,p in enumerate(pk):
    f=p[0]@FRC.T
    for g in GO:
        for t in np.ndindex(5,5,5): Pim.append((((np.array(g.rot)/24)@f+np.array(g.tran)/24+np.array(t)-2)@ORT.T,j))
PX=np.array([q[0] for q in Pim]); PJ=np.array([q[1] for q in Pim]); T=cKDTree(PX); near=[]; allp=[]
for n in names:
    s=gemmi.read_pdb_string(z.read(n).decode("utf8","replace")); ca=np.array([[*r["CA"][0].pos.tolist()] for ch in s[0] for r in ch if ch.name=="A" and 10<r.seqid.num<165 and r.find_atom("CA","*")]); 
    ref=np.array([a[4] for a in AT if a[0]=="A" and a[2]=="CA" and 10<a[1]<165]); off=np.linalg.norm(ca.mean(0)-ref.mean(0)) if len(ca) else 99; rm.append(off)
    for ch in s[0]:
        for r in ch:
            if r.name in STD: continue
            other[r.name if len(r.name)<=3 else r.name]+=1; x=np.array([a.pos.tolist() for a in r if a.element.name!="H"]); d,i=T.query(x); k=d.argmin(); occ=np.mean([a.occ for a in r]); near.append((d[k],n.split("/")[-1][:14],r.name,ch.name,len(x),round(float(occ),2),pk[PJ[i[k]]][3][0][0]))
print("models",len(names),"offset of molecule A from the reference, median %.2f largest %.2f A"%(np.median(rm),max(rm)))
print("hetero groups",len(near),other.most_common(12))
near.sort(key=lambda q:q[0]); print("closest to any of the four peaks"); [print("   %.1f A  %s %s chain %s, %d atoms, occupancy %.2f, peak at %s"%q) for q in near[:25]]
d=np.array([q[0] for q in near]); print("within 2, 3, 4, 6 A of a peak",[(t,int((d<t).sum())) for t in (2,3,4,6)])
# DMSO modelled anywhere
print("DMSO groups",[q for q in near if q[2]=="DMS"][:10])
