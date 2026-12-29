"""The same for 32 crystals around the refined and the starting structure.
Cells as run, in order; later cells use names set by earlier ones."""

import pickle,numpy as np,pandas as pd,gemmi
L=["scale","rigid","stretch","warp","B","density"]; g=lambda t,n,s=0:pickle.load(open(f"{R}/run_{t}/free_{n}_{s}.pkl","rb")); rg=np.random.default_rng(0)
EE={t:{k:g(t,k) for k in L} for t in("new","old")}; fr=EE["new"]["scale"]["fr"]; nf=fr.sum(); ix=rg.integers(0,nf,(4000,nf)); print("free",nf,"same free rows",(fr==EE["old"]["scale"]["fr"]).all())
def cmp_(a,b,key="LF"): d=a[key][fr]-b[key][fr]; m=np.nanmean(d,1); return np.nanmean(np.nansum(d,0)),np.quantile(m[ix].mean(1),[.025,.975])*nf,int((np.nansum(d,0)>0).sum())
for t in EE:
    print("==",t); E=EE[t]
    for a,b in list(zip(L[1:],L[:-1]))+[("B","scale"),("density","scale")]: m,ci,k=cmp_(E[a],E[b]); print("  %-8s over %-8s drop per crystal %.1f [%.1f, %.1f] %d/32"%(a,b,m,*ci,k))
    for a,b in(("rigid","scale"),("warp","stretch"),("B","scale")): m,ci,k=cmp_(E[a],E[b],"LM"); print("  usual version %s over %s %.2f [%.2f, %.2f] %d/32"%(a,b,m,*ci,k))
for s in range(3): r=g("new","warp-random",s); m,ci,k=cmp_(r,EE["new"]["stretch"]); m2,c2,k2=cmp_(EE["new"]["warp"],r); print("random warp over stretch %.1f [%.1f, %.1f] %d/32 | real over random %.1f [%.1f, %.1f] %d/32"%(m,*ci,k,m2,*c2,k2))
print("new structure over old, usual free LL (B layer): %.1f [%.1f, %.1f] %d/32"%(lambda x:(x[0],*x[1],x[2]))(cmp_(EE["new"]["B"],EE["old"]["B"],"LM"))); print("new over old, series, full: ",cmp_(EE["new"]["density"],EE["old"]["density"]),"B layer",cmp_(EE["new"]["B"],EE["old"]["B"]),"warp",cmp_(EE["new"]["warp"],EE["old"]["warp"]))
Q={t:pickle.load(open(f"{R}/run_{t}/joint_work.pkl","rb"))["F"] for t in EE}; q=lambda A:np.linalg.qr(A-A.mean(0))[0]; print("warp numbers new vs old, cosines",np.linalg.svd(q(Q["new"].al).T@q(Q["old"].al),compute_uv=False).round(3))
C=np.load(F+"/coord_warp.npz"); al34=json.load(open(F+"/ids.json")); kp=[i for i,d in enumerate(al34) if d[-4:] not in("0102","0113")]; Wp=C["Wp"][kp]; Wp=Wp-Wp.mean(0); u=np.linalg.svd(Wp,full_matrices=False)[0][:,:3]; print("warp numbers, first-order fit vs PDB models, r",np.round(np.corrcoef(Q["new"].al.T,u.T)[:3,3:],2).tolist(),"cosines",np.linalg.svd(q(Q["new"].al).T@q(u),compute_uv=False).round(3))
a=gemmi.read_structure(W+"/mac1/input_P0110.pdb"); b=gemmi.read_structure(R+"/s1.pdb"); 
x,y=[[(c.name,r.seqid.num,t.name,r.name,t.b_iso,np.array(st.cell.fractionalize(t.pos).tolist())) for c in st[0] for r in c for t in r] for st in(a,b)]; O=np.array(b.cell.orth.mat.tolist()); D=np.array([np.linalg.norm(O@(p[5]-w[5])) for p,w in zip(x,y)]); wt=np.array([p[3]=="HOH" for p in x]); print("shift protein rms %.3f waters %.3f largest protein"%(np.sqrt((D[~wt]**2).mean()),np.sqrt((D[wt]**2).mean())),[(x[i][:4],round(D[i],2)) for i in np.argsort(-D*(~wt))[:6]])
import shutil; os.makedirs("/home/claude/results",exist_ok=True); shutil.copy(R+"/s1.pdb","mac1_shared_structure_32.pdb")
T=pd.DataFrame({"crystal":ids}); 
for t in EE:
    for k in L: T[f"free_minus_LL_{'refined' if t=='new' else 'starting'}_{k}"]=(-np.nansum(EE[t][k]["LF"][fr],0)).round(2)
T.to_csv("mac1_free_LL_32.csv",index=False); print(os.getcwd(),open(R+"/s1.log").read().count("free"))


# ---- next cell

os.environ.update(REFPDB=R+"/s1.pdb",RUNDIR="run_new"); sys.path.insert(0,R)
Q={t:pickle.load(open(f"{R}/run_{t}/joint_work.pkl","rb"))["F"] for t in EE}; q=lambda A:np.linalg.qr(A-A.mean(0))[0]; print("warp numbers new vs old, cosines",np.linalg.svd(q(Q["new"].al).T@q(Q["old"].al),compute_uv=False).round(3))
C=np.load(F+"/coord_warp.npz"); al34=json.load(open(F+"/ids.json")); kp=[i for i,d in enumerate(al34) if d[-4:] not in("0102","0113")]; Wp=C["Wp"][kp]; Wp=Wp-Wp.mean(0); u=np.linalg.svd(Wp,full_matrices=False)[0][:,:3]; print("first-order fit vs PDB models, r",np.round(np.corrcoef(Q["new"].al.T,u.T)[:3,3:],2).tolist(),"cosines",np.linalg.svd(q(Q["new"].al).T@q(u),compute_uv=False).round(3))
a=gemmi.read_structure(W+"/mac1/input_P0110.pdb"); b=gemmi.read_structure(R+"/s1.pdb")
x,y=[[(c.name,r.seqid.num,t.name,r.name,t.b_iso,np.array(st.cell.fractionalize(t.pos).tolist())) for c in st[0] for r in c for t in r] for st in(a,b)]; O=np.array(b.cell.orth.mat.tolist()); D=np.array([np.linalg.norm(O@(p[5]-w[5])) for p,w in zip(x,y)]); wt=np.array([p[3]=="HOH" for p in x]); print("shift protein rms %.3f waters %.3f largest protein"%(np.sqrt((D[~wt]**2).mean()),np.sqrt((D[wt]**2).mean())),[(x[i][:4],round(D[i],2)) for i in np.argsort(-D*(~wt))[:6]])
import shutil; shutil.copy(R+"/s1.pdb","mac1_shared_structure_32.pdb")
T=pd.DataFrame({"crystal":ids}); 
for t in EE:
    for k in L: T[f"free_minus_LL_{'refined' if t=='new' else 'starting'}_{k}"]=(-np.nansum(EE[t][k]["LF"][fr],0)).round(2)
T.to_csv("mac1_free_LL_32.csv",index=False); print(os.getcwd(),b.cell,"HEAD",open("mac1_shared_structure_32.pdb").read()[:80])


# ---- next cell

s=open("mac1_shared_structure_32.pdb").read().splitlines(); s=[l for l in s if not l.startswith("REMARK")]
h=["SHARED STRUCTURE OF 32 MAC1 DMSO CRYSTALS (ZENODO 6974665), WITHOUT P0102","AND P0113. REFINED AGAINST POOLED INTENSITIES TO 1.05 A, INTENSITY","LIKELIHOOD, COORDINATES AND ISOTROPIC B. STARTED FROM THE UCSF-P0110 MODEL.","R WORK 0.1774, R FREE 0.1934 (6923 FREE REFLECTIONS). NO HYDROGENS,","NO ALTERNATE CONFORMATIONS, NO ANISOTROPIC B."]
k=next((i for i,l in enumerate(s) if l.startswith("CRYST1")),0); s[k:k]=["REMARK   3 "+x for x in h]; open("mac1_shared_structure_32.pdb","w").write("\n".join(s)+"\n"); q=gemmi.read_structure("mac1_shared_structure_32.pdb"); print(q.cell,sum(1 for c in q[0] for r in c for a in r)); print("\n".join(s[:9]))

