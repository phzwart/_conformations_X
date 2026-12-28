"""Spill-over control: the atom changes of S99T C115S, and nothing else, put into wild-type intensities; same scan, mutated residues taken out."""
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"; os.environ["OMP_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import imutwarp as W
from ijoint import *
from iwinmut2 import win
def dE(M):
    H=M["hkl"].astype(float); cell=gemmi.UnitCell(*dat["3K0N"]["cell"]); O=np.array(cell.frac.mat.tolist()); q=1/M["dref"]**2/4; ff=lambda e:sum(a*np.exp(-b*q) for a,b in zip(gemmi.Element(e).it92.a,gemmi.Element(e).it92.b))+gemmi.Element(e).it92.c; ops=[(np.array(o.rot)/24,np.array(o.tran)/24) for o in GO]
    sf=lambda x,e,B:ff(e)*np.exp(-B*q)*sum(np.exp(2j*np.pi*((H@R)@(O@x)+H@t)) for R,t in ops)
    P={(a[0],a[2]):(a[4],a[5]) for a in A0}; sg,Bs=P[115,"SG"]; cb,_=P[115,"CB"]; og=cb+(sg-cb)/np.linalg.norm(sg-cb)*1.42; F=sf(og,"O",Bs)-sf(sg,"S",Bs)
    ca,cb,og=P[99,"CA"][0],P[99,"CB"][0],P[99,"OG"][0]; ax=(cb-ca)/np.linalg.norm(cb-ca); v=og-cb; v=v/np.linalg.norm(v); from_=Ro.from_rotvec(np.radians(-120)*ax).apply(v); F=F+sf(cb+1.52*from_,"C",P[99,"OG"][1]); return F*np.conj(M["phase"])/np.sqrt(M["eps"]*M["Sig"])
from scipy.spatial.transform import Rotation as Ro
if __name__=="__main__":
    M=prep(); R,U=nuis(M); FS=shifts(M); d=dE(M); full=tuple(range(6)); lo=lambda n:tuple(x for x in full if x!=n); S={}; ec=M["ec"]; orig=W.crystal; print("size of the atom changes, share of mean amplitude %.3f"%np.sqrt((abs(d)**2).mean()/(ec**2).mean()),flush=True)
    for n in(0,1,2):
        def cr(M_,U_,who): Z,s,ob,u=orig(M_,U_,WT6[n]); b=np.sqrt(np.maximum(Z,0)); return Z+abs(b+d)**2-b**2,s,ob,u
        W.crystal=cr; who="mutplant_"+WT6[n]; W.layer((lo(n),who,"Q2_K0"))
        z=win(M,FS,R,lo(n),who,"Q2_K0",0); z2=win(M,FS,R,lo(n),who,"Q2_K0",0,out=(99,115)); S[n]=(z,z2); f=lambda z:[(BYR[i],round(float(z[i]),1)) for i in np.argsort(-z)[:12]]; print(WT6[n],"scan",f(z),"\n   mutated residues taken out",f(z2),{r:round(float(z2[BYR.index(r)]),1) for r in(94,95,96,97,112,113,114,61,62,63)},flush=True)
    pickle.dump(S,open(OUT/"plantmut.pkl","wb"))
