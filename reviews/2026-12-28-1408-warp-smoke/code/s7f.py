"""Occupancy of every ligand pose of the deposit in the difference map of every crystal (movement and B taken out, 20 to 1.6 A, series of the 32). Is S7F of 5SPU in P0102 and P0113?"""
import sys,io,zipfile,urllib.request; sys.path.insert(0,".")
import c32; from c32 import *
Q=pickle.load(open(DA/"two.pkl","rb")); R=Q["R"]["movement"]; L=prep(); M=hi2.high(); H=np.r_[L["hkl"],M["hkl"]].astype(float); cen=np.r_[L["cen"],M["cen"]]; amp=np.r_[np.sqrt(L["eps"]*L["Sig"]),np.sqrt(M["eps"]*M["Sig"])]; ph=np.r_[L["phase"],M["phase"]]; q4=1/np.r_[L["dref"],M["dref"]]**2/4; sh=np.r_[L["shell"],M["shell"]+NS]; nm=[i[-4:] for i in IDS]
FF={}
def form(e):
    if e not in FF: c=gemmi.Element(e).it92; FF[e]=sum(a*np.exp(-b*q4) for a,b in zip(c.a,c.b))+c.c
    return FF[e]
def column(el,x,B=25.):
    fr=x@FRC.T; w=np.exp(-B*q4); o=0
    for g in GO: hR=H@(np.array(g.rot)/24); o=o+(sum(form(e)*np.exp(2j*np.pi*(hR@f)) for e,f in zip(el,fr)))*np.exp(2j*np.pi*(H@(np.array(g.tran)/24)))
    return (o*w*np.conj(ph)/amp).real
b=urllib.request.urlopen("https://zenodo.org/records/6974665/files/mac1_ligand-bound_states.zip?download=1",timeout=600).read(); z=zipfile.ZipFile(io.BytesIO(b)); STD=set(gemmi.expand_one_letter_sequence("ACDEFGHIKLMNPQRSTVWY",gemmi.ResidueKind.AA))|{"HOH"}
ref={(a[0],a[1]):a[4] for a in AT if a[2]=="CA"}; P=[]; ow={"O":1}
W0=np.array([a[4] for a in WAT]); bw=np.array([a[5] for a in WAT])
for n in z.namelist():
    if not n.endswith(".pdb") or n.startswith("__"): continue
    s=gemmi.read_pdb_string(z.read(n).decode("utf8","replace")); ca={(ch.name,r.seqid.num):np.array(r["CA"][0].pos.tolist()) for ch in s[0] for r in ch if r.find_atom("CA","*") and r.name in STD}; k=[q for q in ca if q in ref and q[1]>6]
    if len(k)<200: continue
    X=np.array([ca[q] for q in k]); Y=np.array([ref[q] for q in k]); mx,my=X.mean(0),Y.mean(0); u,_,v=np.linalg.svd((X-mx).T@(Y-my)); S=np.diag([1,1,np.sign(np.linalg.det(u@v))]); rot=(u@S@v).T
    for ch in s[0]:
        for r in ch:
            if r.name in STD or r.name in ("CL","NA","MG"): continue
            at=[a for a in r if a.element.name not in ("H","D")]
            if len(at)<4: continue
            x=(np.array([a.pos.tolist() for a in at])-mx)@rot.T+my; P.append((n.split("/")[-1][:4],r.name,ch.name,[a.element.name for a in at],x,float(np.mean([a.occ for a in at])),r))
print("ligand poses",len(P)); wt=1/np.array([np.mean(R[sh==s_][:,K32]**2) for s_ in range(2*NS)])[sh]; wt*=np.where(cen,1,2)
# waters of the common model closer than 2.4 A to the ligand leave when it binds
Wc,Iw,_=copies(W0); tw=cKDTree(Wc); inb=lambda x:((x@FRC.T)-np.floor(x@FRC.T))@ORT.T
def occ(c): return (c@(wt[:,None]*R))/(c@(wt*c))
res=[]
for p in P:
    c=column(p[3],p[4]); near=sorted({int(Iw[i]) for q in tw.query_ball_point(inb(p[4]),2.4) for i in q}); cw=sum((column(["O"],W0[i:i+1],bw[i]) for i in near),np.zeros(len(c))); res.append((occ(c),occ(c-cw) if near else occ(c),near))
O=np.array([r[0] for r in res]); Ow=np.array([r[1] for r in res]); ij=[i for i,p in enumerate(P) if p[1]=="S7F"]
for lab,X in (("ligand added",O),("ligand added, overlapping waters removed",Ow)):
    s=X[:,K32].std(1); t=X[:,TWO]/s[:,None]; both=t.min(1); od=np.argsort(-both); print("\n"+lab)
    for i in ij: print("  S7F in",P[i][0],"modelled occupancy %.2f | P0102 %.3f P0113 %.3f | the 32: mean %.3f sd %.3f largest %.3f | in sd %.1f %.1f | rank among all poses %d of %d"%(P[i][5],*X[i,TWO],X[i,K32].mean(),s[i],X[i,K32].max(),*t[i],list(od).index(i)+1,len(P)),"waters",[WAT[w][1] for w in res[i][2]])
    print("  best poses for the two:",[(P[i][0],P[i][1],P[i][2],len(P[i][3]),X[i,TWO].round(3).tolist(),t[i].round(1).tolist()) for i in od[:6]])
i=ij[0]; nl=np.array([(lambda e:(res_:=None) or (column(P[i][3],P[i][4])@(wt*R[:,TWO].mean(1)*e))/(column(P[i][3],P[i][4])@(wt*column(P[i][3],P[i][4]))))(np.random.default_rng(q).choice([-1.,1.],len(wt))) for q in range(300)]); print("\nS7F, average of the two %.3f, maps with random signs sd %.4f largest of 300 %.4f"%(O[i,TWO].mean(),nl.std(),abs(nl).max()))
# atom by atom
c_=[column([e],x[None]) for e,x in zip(P[i][3],P[i][4])]; av=R[:,TWO].mean(1); print("density at each atom, as occupancy, the two | the 32 range"); 
for a,x,cc in zip([a.name for a in P[i][6] if a.element.name not in ("H","D")],P[i][4],c_): o=occ(cc); d,j=cKDTree(copies(X0_)[0]).query(inb(x[None])); k=copies(X0_)[1][j[0]]; print("   %-4s %+.2f %+.2f | %+.2f to %+.2f | %.1f A from %s%d %s"%(a,*o[TWO],o[K32].min(),o[K32].max(),d[0],AT[k][0],AT[k][1],AT[k][2]))
# small shifts and turns of the pose
from scipy.spatial.transform import Rotation
rg=np.random.default_rng(1); best=[]; x0=P[i][4]; m=x0.mean(0)
def score(x): c=column(P[i][3],x); g=c@(wt*av); return g*abs(g)/(c@(wt*c)),g/(c@(wt*c))
b0=score(x0); cur=(b0,x0)
for it in range(260): y=(cur[1]-cur[1].mean(0))@Rotation.from_rotvec(rg.normal(size=3)*.12).as_matrix()+cur[1].mean(0)+rg.normal(size=3)*.25; s_=score(y); cur=(s_,y) if s_[0]>cur[0][0] and np.linalg.norm(y-x0,axis=1).mean()<2.5 else cur
print("pose as deposited: occupancy %.3f, chi-square gain %.1f; after small moves %.3f, %.1f, moved %.1f A"%(b0[1],b0[0],cur[0][1],cur[0][0],np.linalg.norm(cur[1]-x0,axis=1).mean()))
