"""Warp from the deposited coordinates against the first-order fit; R values; cell test; figure.
Cells as run, in order; later cells use names set by earlier ones."""

import os,sys,pickle,json; F=os.environ["CS_WORKDIR"]+"/.cache/fit"; sys.path.insert(0,F); sys.dont_write_bytecode=True
import numpy as np, gemmi, iw, lr
from iw import AT,AC,XA,NA,IDS,OUT
from scipy.stats import spearmanr
z_=np.load(str(OUT)+"/lr/B0.npz",allow_pickle=True); B=z_["B"].astype(float); lab=[tuple(x) for x in z_["lab"].tolist()]; typ=np.array([l[0] for l in lab]); mol=np.array([l[1] for l in lab])
N=34; POS=np.array([a[4] for a in AT]); BB=np.array([a[5] for a in AT]); X=np.full((N,NA,3),np.nan)
for n,d in enumerate(IDS):
    s=gemmi.read_structure(f"{F}/data/{d}/{d}_dimple_refined.pdb"); q={}
    for ch in s[0]:
        for r in ch:
            for a in r: q.setdefault((ch.name,r.seqid.num,a.name),a.pos.tolist())
    for i,a in enumerate(AT):
        p=q.get((a[0],a[1],a[2]))
        if p: X[n,i]=p
has=np.isfinite(X).all((0,2)); print("atoms",NA,"present in all models",has.sum())
def sup(x,ref):
    a=x-x.mean(0); b=ref-ref.mean(0); u,_,v=np.linalg.svd(a.T@b); D=np.diag([1,1,np.sign(np.linalg.det(u@v))]); return a@(u@D@v)+ref.mean(0)
Dv=np.zeros((N,NA,3)); flip=np.zeros(NA,bool)
for c in (0,1):
    i=np.where((AC==c)&has)[0]; 
    # leave atoms whose place jumps (>0.3 A from the mean anywhere) out of the superposition and the warp fit
    Y=np.array([sup(X[n,i],POS[i]) for n in range(N)]); 
    for _ in range(3):
        m=np.median(Y,0); g=np.sqrt(((Y-m)**2).sum(2)).max(0)<.3; mm=Y[:,g].mean(0); Y2=[]
        for n in range(N):
            a0=X[n,i][g]; ca,cb=a0.mean(0),mm.mean(0); u,_,v=np.linalg.svd((a0-ca).T@(mm-cb)); R=u@np.diag([1,1,np.sign(np.linalg.det(u@v))])@v; Y2.append((X[n,i]-ca)@R+cb)
        Y=np.array(Y2)
    # turn the frame of the mean onto the reference, for the basis
    Dv[:,i]=Y-Y.mean(0); flip[i]=~g
ok=has&~flip; print("atoms left out as jumping",flip.sum(),sorted({(AT[i][0],AT[i][1]) for i in np.where(flip)[0]}))
W3=np.repeat(ok,3)
def split(D,groups):
    """sequential least squares of the deviations onto the groups; returns explained share"""
    use=np.zeros(len(typ),bool); out=[]; Y=D.reshape(len(D),-1)[:,W3]; tot=(Y**2).sum()
    for g in groups: use|=np.isin(typ,g); A=B[W3][:,use]; Q=np.linalg.qr(A)[0]; P=(Y@Q)@Q.T; out.append(((P**2).sum()/tot,int(use.sum())))
    return out,P
gr=[["rigid"],["stretch"],["level0"],["level1"],["level2"]]
S,P=split(Dv,gr); print("cumulative share of variance",[(round(a,3),k) for a,k in S],"of",W3.sum(),"coordinates")
rg=np.random.default_rng(0); ns=[]
for _ in range(20):    # same size per atom, direction and crystal order scrambled atom by atom
    Dn=Dv.copy(); 
    for i in range(NA): Dn[:,i]=Dv[rg.permutation(N),i]
    ns.append([a for a,_ in split(Dn,gr)[0]])
print("same, atoms scrambled independently",np.mean(ns,0).round(3))
rms=lambda D:np.sqrt((D[:,ok]**2).sum(2).mean())
wi=np.char.startswith(typ.astype(str),"level"); A=B[W3]; Qa=np.linalg.qr(A[:,~wi])[0]; Y=Dv.reshape(N,-1)[:,W3]; Yr=Y-(Y@Qa)@Qa.T; Aw=A[:,wi]-Qa@(Qa.T@A[:,wi]); Qw=np.linalg.qr(Aw)[0]; Cw=Yr@Qw; Wp=Cw@Qw.T
f3=lambda V:np.sqrt((V.reshape(len(V),-1,3)**2).sum(2).mean()); print("rms A: total %.4f stretch %.4f warp %.4f local rest %.4f"%(f3(Y),f3((Y@Qa)@Qa.T),f3(Wp),f3(Yr-Wp)))
u,s,v=np.linalg.svd(Wp-Wp.mean(0),full_matrices=False); print("warp component shares",(s**2/(s**2).sum())[:6].round(3),"sizes A",(s[:5]*np.sqrt(3./W3.sum())/np.sqrt(N)).round(4))
cell=np.array([gemmi.read_mtz_file(f"{F}/data/{d}/{d}_original.mtz").cell.parameters[:3] for d in IDS]); print("rank r with a, c:",[(round(spearmanr(u[:,j],cell[:,0])[0],2),round(spearmanr(u[:,j],cell[:,2])[0],2)) for j in range(4)])
zz=u/u.std(0); [print(d,zz[IDS.index(d),:4].round(1)) for d in("UCSF-P0102","UCSF-P0113","UCSF-P0091","UCSF-P0100")]
np.savez(F+"/coord_warp.npz",Dv=Dv,ok=ok,Wp=Wp,Y=Y,Yr=Yr,u=u,s=s,v=v,cell=cell,W3=W3); print(open(F+"/drive.log").read()[-120:])


# ---- next cell

import os,sys,pickle; F=os.environ["CS_WORKDIR"]+"/.cache/fit"; sys.path.insert(0,F); sys.dont_write_bytecode=True
import time
while not (os.path.exists(F+"/d2.5/joint_all.pkl")): time.sleep(3)
time.sleep(2)
import numpy as np, pandas as pd, gemmi, mw
from mw import *
from scipy.stats import spearmanr
C=np.load(F+"/coord_warp.npz"); W3=C["W3"]; Y=C["Y"]; Yr=C["Yr"]; Wp=C["Wp"]; N=34
Bf,lab=fields(0); Bf=Bf.astype(float)[W3]; ty=np.array([l[0] for l in lab]); nd=len(lab); st=ty=="stretch"; lv=np.char.startswith(ty.astype(str),"level")
J_={k:pickle.load(open(str(OUT)+"/joint_%s.pkl"%k,"rb")) for k in("all","work")}
cc=lambda a,b:float((a*b).sum()/np.sqrt((a*a).sum()*(b*b).sum())); f3=lambda V:np.sqrt((V.reshape(len(V),-1,3)**2).sum(2).mean())
rg=np.random.default_rng(1); G={}
for k in J_:
    c=J_[k]["F"].c[:,:nd]; w=c[:,lv]@Bf[:,lv].T; s=c[:,st]@Bf[:,st].T; G[k]=(w,s); S0=Y-Yr
    print("==",k); 
    for nm,j,t in(("warp",w,Wp),("stretch",s,S0),("both",w+s,S0+Wp),("both vs all coordinate differences",w+s,Y)):
        t=t-t.mean(0); r=cc(j,t); nul=[cc(j[rg.permutation(N)],t) for _ in range(2000)]; per=np.array([cc(j[n],t[n]) for n in range(N)])
        print("%-36s size joint %.4f PDB %.4f  r %.3f  slope PDB on joint %.2f  crystals shuffled max %.3f  p %.4f  per crystal median %.2f min %.2f >0 %d/34  share of PDB variance explained %.3f"%(nm,f3(j),f3(t),r,(j*t).sum()/(j*j).sum(),max(nul),(1+sum(x>=r for x in nul))/2001,np.median(per),per.min(),(per>0).sum(),1-((t-j)**2).sum()/(t**2).sum()))
    if k=="all":
        o=[i for i in range(N) if IDS[i][-4:] not in("0102","0113")]; print("warp without P0102 and P0113 r %.3f"%cc(w[o]-w[o].mean(0),Wp[o]-Wp[o].mean(0)))
    al=J_[k]["F"].al; u=C["u"]; print("joint warp numbers vs PDB warp numbers, r",np.round([[np.corrcoef(al[:,i],u[:,j])[0,1] for j in range(3)] for i in range(3)],2).tolist()); q=lambda A:np.linalg.qr(A-A.mean(0))[0]; print("principal cosines of crystal numbers",np.linalg.svd(q(al).T@q(u[:,:3]),compute_uv=False).round(3)); 
    V=(Bf[:,lv]@J_[k]["F"].V[0]); print("overlap of fields, cosines",np.linalg.svd(np.linalg.qr(V)[0].T@C["v"][:3].T,compute_uv=False).round(3))
rr=[np.linalg.svd(np.linalg.qr(Bf[:,lv]@(rg.normal(size=(lv.sum(),3))*np.array([J_["all"]["F"].s2[0][int(t[-1])] for t in ty[lv]])[:,None]**.5))[0].T@C["v"][:3].T,compute_uv=False) for _ in range(50)]; print("random smooth fields, cosines",np.mean(rr,0).round(3),"max",np.max(rr,0).round(3)); print("all vs work warp r %.4f"%cc(G["all"][0],G["work"][0]))
# R values on the reflections to 2.5 A
M=prep(); JJ=mw.setup(0)[1]; fr=J_["work"]["fr"]; root=np.sqrt(M["eps"]*M["Sig"]); sh=M["shell"]; ob=M["obs"]; R0=M["R0"]; ts=np.array([l[0] for l in lab]+[x[0] for x in bfields(0)[1]]); L=J_["work"]["lab"]; tL=np.array([l[0] for l in L]); rig=tL=="rigid"; sL=tL=="stretch"; wL=np.char.startswith(tL.astype(str),"level"); rows=[]
Fw=J_["work"]["F"]; D0m={}
for n,d in enumerate(IDS):
    o=ob[:,n]; Fo=np.sqrt(np.maximum(M["Zo"][:,n],0))*root; row={"crystal":d}
    def RR(P):
        A=np.abs(P)*root; k=np.array([(A[o&~fr&(sh==s)]*Fo[o&~fr&(sh==s)]).sum()/(A[o&~fr&(sh==s)]**2).sum() for s in range(NS)])[sh]; e=np.abs(Fo-k*A); return e[o&~fr].sum()/Fo[o&~fr].sum(), e[o&fr].sum()/Fo[o&fr].sum()
    base=M["ec"]+R0@Fw.c0[n]; use=np.zeros(len(tL),bool); 
    row["scale_w"],row["scale_f"]=RR(base)
    for nm,g in(("rigid",rig),("stretch",sL),("warp",wL),("B",~(rig|sL|wL))): use=use|g; row[nm+"_w"],row[nm+"_f"]=RR(base+JJ[n][:,use]@Fw.c[n][use])
    m=gemmi.read_mtz_file(f"{F}/data/{d}/{d}_dimple_refined.mtz"); a=np.array(m.array); Lb=m.column_labels(); dd=m.make_d_array(); k=(dd>=2.5)&(dd<=20); f,q,x=[a[k][:,Lb.index(t)] for t in("F","FC_ALL_LS","FreeR_flag")]; g=np.isfinite(f)&np.isfinite(q); s_=np.digitize(1/dd[k]**2,np.quantile(1/dd[k]**2,np.linspace(0,1,NS+1)[1:-1])); kk=np.array([(f*q)[g&(x!=0)&(s_==i)].sum()/(q*q)[g&(x!=0)&(s_==i)].sum() for i in range(NS)])[s_]; q=q*kk
    row["dep_w"]=np.abs(f-q)[g&(x!=0)].sum()/f[g&(x!=0)].sum(); row["dep_f"]=np.abs(f-q)[g&(x==0)].sum()/f[g&(x==0)].sum(); rows.append(row)
T=pd.DataFrame(rows); print("free",fr.sum()); print(T.drop(columns="crystal").agg(["mean","min","max"]).T.round(4)); 
for a,b in(("scale","rigid"),("rigid","stretch"),("stretch","warp"),("warp","B")): print(b,"lowers free R in",int((T[b+"_f"]<T[a+"_f"]).sum()),"of 34, mean change %.5f"%(T[b+"_f"]-T[a+"_f"]).mean())
T.to_pickle(F+"/R.pkl"); np.savez(F+"/cmp.npz",w=G["all"][0],s=G["all"][1],ww=G["work"][0],sw=G["work"][1],al=J_["all"]["F"].al,alw=Fw.al)


# ---- next cell

import os
try:  # load Claude Science's figure helpers
    exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    print("figure helpers not loaded")
    apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}
import matplotlib.pyplot as plt
cell=C["cell"]; e=np.c_[cell[:,0]/cell[:,0].mean()-1,cell[:,1]/cell[:,1].mean()-1,cell[:,2]/cell[:,2].mean()-1]
XR=np.array(XA)  # atoms about the centre of their molecule
CS=(XR[None]*e[:,None,:]).reshape(N,-1)[:,W3]; Qs=np.linalg.qr(Bf[:,(ty=="rigid")|st])[0]; Qr=np.linalg.qr(Bf[:,ty=="rigid"])[0]; CS=CS-(CS@Qr)@Qr.T
w,s=G["work"]; S0=Y-Yr; S0=S0-S0.mean(0); S0=S0-(S0@Qr)@Qr.T
for nm,j,t in(("cell change alone vs PDB stretch",CS,S0),("joint stretch alone",s,S0),("joint stretch + cell change",s+CS,S0),("joint stretch - cell change",s-CS,S0),("all: joint stretch + cell + warp vs PDB, every atom",s+CS+w,Y-Y.mean(0))):
    r=cc(j,t); nul=[cc(j[rg.permutation(N)],t) for _ in range(2000)]; per=[cc(j[n],t[n]) for n in range(N)]; print("%-52s size %.4f vs %.4f r %.3f shuffled max %.3f slope %.2f explained %.3f per crystal median %.2f >0 %d"%(nm,f3(j),f3(t),r,max(nul),(j*t).sum()/(j*j).sum(),1-((t-j)**2).sum()/(t**2).sum(),np.median(per),(np.array(per)>0).sum()))
al=J_["work"]["F"].al; u=C["u"][:,:3]; za=al/al.std(0); zu=u/u.std(0)
tab=pd.DataFrame({"crystal":IDS,"cell_a_A":cell[:,0].round(3),"cell_c_A":cell[:,2].round(3)})
for i in range(3): tab[f"joint_warp_{i+1}"]=za[:,i].round(3); tab[f"pdb_warp_{i+1}"]=zu[:,i].round(3)
R=pd.read_pickle(F+"/R.pkl"); 
for a,b in(("joint_R_work_2.5A","B_w"),("joint_R_free_2.5A","B_f"),("deposited_R_work_2.5A","dep_w"),("deposited_R_free_2.5A","dep_f")): tab[a]=R[b].round(4)
tab.to_csv("mac1_joint_vs_pdb.csv",index=False)
apply_figure_style(sizes=(11,10,9)); fig,ax=plt.subplots(1,3,figsize=(9.2,3.5),layout="constrained")
two=np.isin([d[-4:] for d in IDS],("0102","0113"))
for i,a in enumerate(ax):
    a.plot(za[~two,i],zu[~two,i],"o",ms=5,color="#3B6EA5",mec="white",mew=.5,label="32 crystals"); a.plot(za[two,i],zu[two,i],"D",ms=7,color="#C4511D",mec="white",mew=.5,label="P0102 and P0113")
    m=max(abs(za[:,i]).max(),abs(zu[:,i]).max())*1.12; a.plot([-m,m],[-m,m],color="#9A9A9A",lw=.8,zorder=0); a.set_xlim(-m,m); a.set_ylim(-m,m); a.set_aspect("equal"); a.set_title("Warp %d, r = %.2f"%(i+1,np.corrcoef(za[:,i],zu[:,i])[0,1])); a.set_xlabel("Joint fit, 2.5 Å data")
ax[0].set_ylabel("From refined PDB models, 1.05 Å")
h,l=ax[0].get_legend_handles_labels(); fig.legend(h,l,loc="outside lower center",ncols=2)
# Shows: Warp of 34 Mac1 crystals by two routes: three scatter plots, joint fit across, refined PDB models up, in spreads; 32 crystals and the pair P0102 and P0113. Correlations 0.87, 0.84 and 0.90.
# Methods:
# 1. The 34 refined models were superposed per molecule, leaving out one atom that jumps between places.
# 2. Stretch was removed and the rest projected on the smooth warp basis; its three leading patterns give the vertical axis.
# 3. The horizontal axis is each crystal's three warp numbers from the joint fit to intensities to 2.5 Å, free reflections left out.
# 4. Both are divided by their spread over the crystals; the grey line marks equal values.
fig.savefig("mac1_warp_joint_vs_pdb.png"); check_figure(fig,"mac1_warp_joint_vs_pdb.png",final_width_in=9.2,min_pt=8); plt.close(fig)


# ---- next cell
k3=~two; k4=k3&(np.array(IDS)!="UCSF-P0091")
print("32 crystals",[round(np.corrcoef(za[k3,i],zu[k3,i])[0,1],2) for i in range(3)],"31, also without P0091",[round(np.corrcoef(za[k4,i],zu[k4,i])[0,1],2) for i in range(3)])
print((R.B_f-R.B_w).mean(),(R.dep_f-R.dep_w).mean())
