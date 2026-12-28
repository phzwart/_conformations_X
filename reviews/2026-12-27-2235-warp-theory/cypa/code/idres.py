"""Residue by residue: does the change predicted by the density components (from five crystals) agree with the change observed in the sixth? Also: is the gain a re-weighted mean?"""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from idens import *
rng=np.random.default_rng(11); acc=np.where(M["cen"],1,2); fold={}; near=DI<1.8; RES=np.where(near,RA[NI],-1); idx={r:np.where((RES==r).ravel())[0] for r in BYR}; shellm=(DI>=2.4)&(DI<3.5); SR=np.where(shellm,RA[NI],-1); idx2={r:np.where((SR==r).ravel())[0] for r in BYR}
def conc(P,O,ix): return np.array([(P.ravel()[ix[r]]*O.ravel()[ix[r]]).mean() if len(ix[r]) else 0 for r in BYR])/(P.std()*O.std())
tot=np.zeros((2,NR)); nul=np.zeros((60,2,NR)); per=[]; SG=rng.choice([-1,1],(60,len(sh))); Z0=M["Zo"]
for n in full:
    y,w,N,gs,T,dz=setup(n); g=gs[:,None]; res=np.zeros((2,2,NR)); 
    for h,(x,t) in enumerate(((half,~half),(~half,half))):
        A=np.c_[N,T*g]; s=w[x][:,None]*A[x]; G=A[x].T@s; b=np.linalg.solve(G+1e-7*np.eye(len(G))*np.trace(G)/len(G),s.T@y[x]); pred=T@b[-3:]
        s=w[t][:,None]*N[t]; G=N[t].T@s; b=np.linalg.solve(G+1e-7*np.eye(len(G))*np.trace(G)/len(G),s.T@y[t]); r=np.where(t,(y-N@b)/gs,0); vv=np.bincount(sh[t],(w[t]*(y-N@b)[t]**2),10)/np.bincount(sh[t],minlength=10); wt=w*gs**2/(1+w*gs**2*np.mean(pred**2)); r=r*wt; P=grid(pred*acc); O=grid(r*acc); res[h]=[conc(P,O,idx),conc(P,O,idx2)]
        for k in range(60): O_=grid(r*acc*SG[k]); nul[k]+=np.array([conc(P,O_,idx),conc(P,O_,idx2)])/12
    per.append(res.mean(0)); tot+=res.mean(0)/6; print(WT6[n],"mean agreement on protein %.3f, near water shell %.3f"%tuple(res.mean((0,2))),"top residues",[(BYR[i],round(float(res.mean(0)[0,i]),2)) for i in np.argsort(-res.mean(0)[0])[:6]],flush=True)
sd=nul.std(0); mx=[(nul[:,j]/sd[j]).max(1) for j in(0,1)]
bg=tot.mean(1); z=tot/sd; zb=(tot-bg[:,None])/sd
for j,l in enumerate(("protein atoms","adjacent solvent")): print(l,"mean agreement %.3f (noise sd of mean %.4f)"%(bg[j],nul[:,j].mean(1).std()),"| excess over the average residue, top",[(BYR[i],round(float(zb[j,i]),1)) for i in np.argsort(-zb[j])[:12]],"| lowest",[(BYR[i],round(float(zb[j,i]),1)) for i in np.argsort(zb[j])[:5]],"| largest in noise: median %.1f, 95%% %.1f"%(np.median(mx[j]),np.percentile(mx[j],95)))
# whole-cell reference for the mean agreement: same number for random placements
BA=np.array([np.mean([a[5] for a in A0 if a[0]==r]) for r in BYR]); print("agreement against mean B of the residue r %.2f"%np.corrcoef(tot[0],BA)[0,1])
pickle.dump(dict(tot=tot,per=np.array(per),sd=sd,nul=nul,byr=BYR),open(OUT/"dens_res.pkl","wb"))
# pairwise: residuals of the crystals after own motion, scale, B, strain: who resembles whom
o=pickle.load(open(path("fr",full,"base"),"rb")); F=FitBox(o["F"]); R1=np.c_[R0,FS@STR.T]; Y=[];W=[]
for n in full:
    off=(U[:,n]+R1@F.c[n])*F.gsc; ce=L.Cells(np.arange(len(sh)),np.zeros(len(sh),int),Z0[:,n],np.maximum(M["sZ"][:,n],1e-6),M["cen"],sh,np.array([0]),np.arange(len(sh)),np.array([0]),1,1); _,gg,hh=L.cell_loglik(F.z,(F.D[sh,n],F.beta[sh,n],off.real,off.imag),ce,derivs=2); ww=np.maximum(-hh,1e-3); Y.append(np.clip(gg/ww,-3,3)); W.append(ww)
Y=np.array(Y).T; W=np.array(W).T
for lab,k in(("all",slice(None)),("below 3 A",sh<2),("3 to 2 A",(sh>=2)&(sh<6)),("above 2 A",sh>=6)):
    C=np.corrcoef((Y[k]*np.sqrt(W[k])).T); print("correlation of residuals",lab,C.round(2).tolist())
print("noise variance beta by shell and crystal",F.beta.round(4).tolist())
