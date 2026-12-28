import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from mac import *
from scipy.stats import spearmanr
M=prep(); o=pickle.load(open(OUT/"folds_frac"/"fall.pkl","rb")); F=o["FM"]; W=np.asarray(F.W,float); W=W-W.mean(0); N=len(IDS); FS=M["FS"]; sh=M["shell"]
un=lambda V:np.linalg.qr(np.atleast_2d(V).T)[0].T; ov=lambda A,B:float(((un(A)@un(B).T)**2).sum()/len(np.atleast_2d(A)))
s=np.linalg.svd(W,compute_uv=False)**2; print("shares of the smooth field",(s/s.sum())[:8].round(3).tolist(),"rms per crystal",(1000*np.sqrt((W**2).sum(1)/NR)).round(1).tolist())
P=modes(W,4); co=W@P.T/NR; print("mode sizes, 0.001 A rms over crystals",(1000*np.sqrt((co**2).mean(0))).round(1).tolist(),"largest",(1000*abs(co).max(0)).round(1).tolist())
cells=np.array([np.load(OUT/"stage1"/(d+".npz"))["cell"] for d in IDS]); a,c=cells[:,0],cells[:,2]; isg=np.array([np.median(np.load(OUT/"stage1"/(d+".npz"))["I"]/np.load(OUT/"stage1"/(d+".npz"))["sI"]) for d in IDS]); num=np.array([int(d[-4:]) for d in IDS]); nu=np.asarray(F.c,float)
print("cell a range %.2f-%.2f c %.2f-%.2f"%(a.min(),a.max(),c.min(),c.max()))
for k in range(4):
    X=np.c_[np.ones(N),(a-a.mean())/a.std(),(c-c.mean())/c.std()]; b=np.linalg.lstsq(X,co[:,k],rcond=None)[0]; r2=1-((co[:,k]-X@b)**2).sum()/((co[:,k]-co[:,k].mean())**2).sum(); print("mode",k+1,"r with cell a %.2f, c %.2f; both R2 %.2f"%(np.corrcoef(co[:,k],a)[0,1],np.corrcoef(co[:,k],c)[0,1],r2),"| r with I/s %.2f, order %.2f, B %.2f"%tuple(np.corrcoef(co[:,k],v)[0,1] for v in (isg,num,nu[:,0])),"coef",(1000*co[:,k]).round(0).astype(int).tolist())
# strain of the two molecules against the cell
St=nu[:,17:]; ea=a/a.mean()-1; ec=c/c.mean()-1; E=St/15
for m,cn in enumerate("AB"): e=E[:,6*m:6*m+6]; print("molecule",cn,"strain along a,b against cell a: slope %.2f %.2f r %.2f %.2f; along c: slope %.2f r %.2f"%(e[:,0]@ea/(ea@ea),e[:,1]@ea/(ea@ea),np.corrcoef(e[:,0],ea)[0,1],np.corrcoef(e[:,1],ea)[0,1],e[:,2]@ec/(ec@ec),np.corrcoef(e[:,2],ec)[0,1]))
# rigid motion: rotation of each molecule against cell
rot=np.degrees(nu[:,11:17]/15); print("refitted tilt rms deg A,B",np.sqrt((rot[:,:3]**2).sum(1).mean()).round(3),np.sqrt((rot[:,3:]**2).sum(1).mean()).round(3))
# folds
Q=[pickle.load(open(OUT/"folds_frac"/("f%d.pkl"%k),"rb")) for k in range(6) if (OUT/"folds_frac"/("f%d.pkl"%k)).exists()]
for q in (1,2,4): print("overlap of first",q,"modes, all crystals against folds",[round(ov(modes(np.asarray(x["FM"].W,float),q),P[:q]),2) for x in Q])
# the two molecules
ia=[i for i in range(NR) if CH[i]=="A" and ("B",RES[i][1]) in RI]; ib=[RI["B",RES[i][1]] for i in ia]; X=CA[ib]; Y=CA[ia]; mx,my=X.mean(0),Y.mean(0); u,_,v=np.linalg.svd((X-mx).T@(Y-my)); Rm=(u@np.diag([1,1,np.sign(np.linalg.det(u@v))])@v).T; print("two molecules: rmsd %.2f A, rotation %.0f deg"%(np.sqrt((((X-mx)@Rm.T+my-Y)**2).sum(1).mean()),np.degrees(np.arccos((np.trace(Rm)-1)/2))))
Lk=np.linalg.cholesky(np.exp(-D2/2/16)*SAME+1e-6*np.eye(NR)); rg=np.random.default_rng(4); NUL=np.array([pr((Lk@rg.normal(size=(NR,3))).T.ravel()) for _ in range(2000)]); f3=lambda w:w.reshape(3,NR).T; cc=lambda p,q:(p*q).sum()/np.sqrt((p*p).sum()*(q*q).sum())
ab=lambda w:cc(f3(w)[ia],f3(w)[ib]@Rm.T); nl=np.array([ab(w) for w in NUL]); print("random smooth fields: |r| between molecules 95%% %.2f"%np.percentile(abs(nl),95))
for k in range(4): r=ab(P[k]); w=f3(P[k]); print("mode",k+1,"molecule A against B, same frame r %.2f (p %.4f)"%(r,(abs(nl)>=abs(r)).mean()),"share in A %.2f"%((w[CH=="A"]**2).sum()/(w**2).sum()))
WA=np.array([f3(w)[ia].ravel() for w in W]); WB=np.array([(f3(w)[ib]@Rm.T).ravel() for w in W]); print("per crystal r(A,B)",[round(cc(x,y),2) for x,y in zip(WA,WB)][:12]); cr=np.linalg.svd(un(np.linalg.svd(WA,full_matrices=False)[2][:2])@un(np.linalg.svd(WB,full_matrices=False)[2][:2]).T,compute_uv=False); print("first two directions of A alone and B alone, principal cosines",cr.round(2).tolist())
for k in range(3):
    w=np.linalg.norm(f3(P[k]),axis=1)
    for cn in "AB": i=[j for j in np.argsort(-w) if CH[j]==cn][:16]; print("mode",k+1,cn,"moves most",sorted((RES[j][1],round(float(w[j]),1)) for j in i))
# normal modes of one molecule alone
def anm(ids,cut):
    n=len(ids); X=CA[ids]; H=np.zeros((n,n,3,3)); d=X[None]-X[:,None]; r2=(d**2).sum(-1); k=(r2<cut**2)&(r2>0); g=np.where(k[...,None,None],d[...,:,None]*d[...,None,:]/np.maximum(r2,1e-9)[...,None,None],0); H=-g
    for i in range(n): H[i,i]=g[i].sum(0)
    w,V=np.linalg.eigh(H.transpose(0,2,1,3).reshape(3*n,3*n)); return V[:,6:].T.reshape(-1,n,3)
for cn in "AB":
    i=np.where(CH==cn)[0]
    for cut in (10,13): 
        V=anm(i,cut)[:20].reshape(20,-1); 
        for k in range(2):
            t=f3(P[k])[i].ravel(); t=t/np.linalg.norm(t); x=((V@t)**2).sum(); z=[]
            for w in NUL[:1000]: q=f3(w)[i].ravel(); q=q/np.linalg.norm(q); z.append(((V@q)**2).sum())
            print("molecule",cn,"network",cut,"A: mode",k+1,"within 20 lowest %.2f, random %.2f (95%% %.2f, max %.2f)"%(x,np.mean(z),np.percentile(z,95),max(z)))
# what are the density components fitted without movement?
o0=pickle.load(open(OUT/"folds"/"fall.pkl","rb")); o["FA3"]=o0["FA3"]; o["lamA"]=o0["lamA"]; o["lamM"]={3:o["FM3"].lam}; om=pickle.load(open(OUT/"modes.pkl","rb")); print("overlap with the modes of the first fit",round(ov(P[:2],om["P"][:2]),3),"r of coefficients",[round(float(np.corrcoef(co[:,k],om["co"][:,k])[0,1]),3) for k in range(2)]); A3=np.asarray(o["FA3"].A,float); mv=np.c_[nu[:,5:],co]; mvz=(mv-mv.mean(0))/mv.std(0); 
for k in range(3): 
    y=A3[:,k]-A3[:,k].mean(); print("component",k+1,"fitted without movement: r with modes 1-4",[round(np.corrcoef(y,co[:,j])[0,1],2) for j in range(4)],"cell a %.2f c %.2f"%(np.corrcoef(y,a)[0,1],np.corrcoef(y,c)[0,1]))
def sub(T,B,w):   # share of the weighted component variance inside the movement columns
    s=np.sqrt(w)[:,None]; q=np.linalg.qr(B*s)[0]; t=T*s; return ((q.T@t)**2).sum(0)/(t**2).sum(0)
TA=np.asarray(o["FA3"].T,float); g=o["FA3"].gsc[:,None]; w=1/np.maximum(np.bincount(sh,(TA**2).sum(1),NS)/np.bincount(sh,minlength=NS),1e-9)[sh]; Bm=np.c_[M["RG"],FS@STR.T,FS@P.T].real*g; rr=np.random.default_rng(2)
print("share of each such component inside rigid motion, stretch and 4 modes",sub(TA,Bm,w).round(2).tolist(),"random-sign component",sub(TA*rr.choice([-1,1],TA.shape),Bm,w).round(3).tolist(),"| rigid+stretch only",sub(TA,Bm[:,:24],w).round(2).tolist())
print("component variance per shell without movement",o["lamA"][3].sum(1).round(5).tolist()); print("component variance per shell with movement   ",o["lamM"][3].sum(1).round(5).tolist())
pickle.dump(dict(P=P,co=co,W=W,a=a,c=c,num=num,isg=isg,Rm=Rm,ia=ia,ib=ib),open(OUT/"modes_frac.pkl","wb"))
