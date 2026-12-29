"""What the two crystals have in common, against the other 32: cell, placement, scaling, quality, history, contacts."""
import sys; sys.path.insert(0,".")
import mw; from mw import *
from r32 import TWO,K32
import re
def head(i):
    m=gemmi.read_mtz_file(str(DATA/i/(i+"_original.mtz"))); return m
rows={}; hist={}
F=pickle.load(open(DM/"k33_d0_all.pkl","rb"))["F"]
for n,i in enumerate(IDS):
    m=head(i); z=np.load(HERE/"d1.6"/"stage1"/(i+".npz")); a=np.array(m.array); lb=m.column_labels(); k=[j for j,l in enumerate(lb) if l.startswith("IMEAN")][0]; d=np.asarray(m.make_d_array(),float); ok=np.isfinite(a[:,k])&(a[:,k+1]>0); I,s=a[ok,k],a[ok,k+1]; dd=d[ok]; hist[i]=(m.title,m.history,m.datasets[-1].dataset_name,m.datasets[-1].crystal_name)
    cell,P=place(i); q=(dd<2.5)&(dd>1.3); x=1/dd[q]**2; b=np.histogram(x,20)[1]; w=np.digitize(x,b); lw=np.polyfit([x[w==j].mean() for j in range(1,20)],[np.log(I[q][w==j].mean()) for j in range(1,20)],1)[0]; c=z["cell"]
    # pose of molecule B relative to A, and of A in the cell
    RA,ax,ay,_=P["A"]; RB,bx,by,_=P["B"]; Rr=RA.T@RB; ang=np.degrees(np.arccos(np.clip((np.trace(Rr)-1)/2,-1,1))); wa=np.degrees(np.arccos(np.clip((np.trace(RA)-1)/2,-1,1))); wb=np.degrees(np.arccos(np.clip((np.trace(RB)-1)/2,-1,1)))
    st=gemmi.read_structure(str(DATA/i/(i+"_dimple_refined.pdb"))); wat=sum(r.name=="HOH" for ch in st[0] for r in ch); txt=open(DATA/i/(i+"_dimple_refined.pdb")).read()[:60000]; rf=re.findall(r"R VALUE\s+\(WORKING SET\)\s*:\s*([\d.]+)|FREE R VALUE\s*:\s*([\d.]+)",txt); rf=[float(u or v) for u,v in rf][:2]
    ca={(ch.name,r.seqid.num):(r["CA"][0].b_iso) for ch in st[0] for r in ch if r.find_atom("CA","*")}
    rows[i]=dict(a=c[0],c=c[2],V=c[0]*c[1]*c[2],c_over_a=c[2]/c[0],Wilson_B=-2*lw,I_over_s_all=np.median(I/s),I_over_s_low=np.median((I/s)[dd>4]),I_over_s_1p3=np.median((I/s)[(dd<1.4)&(dd>1.25)]),n=len(I),k_sol=float(z["k_sol"]),b_sol=float(z["b_sol"]),rms_place_A=P["A"][3],rms_place_B=P["B"][3],turn_A=wa,turn_B=wb,turn_AB=ang,waters=wat,Rw=rf[0] if rf else np.nan,Rf=rf[1] if len(rf)>1 else np.nan,B_CA_A=np.mean([v for k_,v in ca.items() if k_[0]=="A"]),B_CA_B=np.mean([v for k_,v in ca.items() if k_[0]=="B"]),order=int(i[-4:]))
two=[IDS[j] for j in TWO]; oth=[IDS[j] for j in K32]; print("%-14s %10s %10s | %10s %10s %10s %10s | z of the two, places in the ranking of 34"%("",*[t[-5:] for t in two],"mean 32","sd","min","max"))
for k in rows[IDS[0]]:
    o=np.array([rows[i][k] for i in oth],float); t=[rows[i][k] for i in two]; al=np.array([rows[i][k] for i in IDS],float); rk=[int((al<x).sum())+1 for x in t]; print("%-14s %10.4f %10.4f | %10.4f %10.4f %10.4f %10.4f | %5.1f %5.1f  %s"%(k,*t,np.nanmean(o),np.nanstd(o),np.nanmin(o),np.nanmax(o),*[(x-np.nanmean(o))/np.nanstd(o) for x in t],rk))
for i in two+oth[:3]: print(i,hist[i][0],hist[i][2:],"|".join(h.strip() for h in hist[i][1][:12]))
import collections
dates=collections.defaultdict(list)
for i in IDS:
    s=" ".join([hist[i][0]]+list(hist[i][1])); d=re.findall(r"run on (\S+)",hist[i][0]); p=re.findall(r"/wynton\S*",s); t=re.findall(r"From \S+\s+(\d+/ ?\d+/\d+ \d+:\d+)",s); dates[(d[0] if d else None,p[0] if p else None,t[-1][:10] if t else None)].append(i[-4:])
for k,v in dates.items(): print(k,v)
print("neighbours in number around the two", [(i[-4:],round(rows[i]["a"],2),round(rows[i]["c"],2)) for i in IDS if abs(int(i[-4:])-102)<=6 or abs(int(i[-4:])-113)<=6])
# contacts of the places that differ, with symmetry copies
Pp,Ip,Op=copies(X0_); fr0=X0_@FRC.T; sh=np.floor(fr0); X1=(fr0-sh)@ORT.T; tr=cKDTree(Pp)
for ch,rs in (("A",(1,2,3,4,5,6)),("B",(98,99,100,104,105,106)),("B",(132,133,134)),("A",(105,)),("A",(14,31))):
    c=collections.Counter()
    for r in rs:
        ii=[j for j,a in enumerate(AT) if a[0]==ch and a[1]==r]
        for j in ii:
            for t in tr.query_ball_point(X1[j],4.2):
                at=AT[Ip[t]]; 
                same=at[0]==ch and abs(at[1]-r)<=4
                v=Pp[t]-X1[j]; dist0=np.linalg.norm(X0_[Ip[t]]-X0_[j]); own=abs(dist0-np.linalg.norm(v))<.05
                if own and at[0]==ch: continue
                c[("%s%d"%(at[0],at[1]),"same asymmetric unit" if own else "symmetry copy")]+=1
    print("contacts within 4.2 A of",ch,rs,c.most_common(14))
print("first residues in the model",[r for r in RES if r[1]<6][:12],"mean B of A1-A6",round(float(np.mean([a[5] for a in AT if a[0]=="A" and a[1]<=6])),1),"B1-B6",round(float(np.mean([a[5] for a in AT if a[0]=="B" and a[1]<=6])),1))
