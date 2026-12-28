"""Leftover of one crystal against the wild-type model, in stitched three-residue windows; score = half against half. args: tag"""
import os; os.environ["OPENBLAS_NUM_THREADS"]="2"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ijoint import *
NF,NS_=8,24
def win(M,FS,R,tr,who,tag,seed,h=1,out=(),raw=False):
    from iwin import moved
    o=pickle.load(open(OUT/"joint"/("mut_%s_%s_%s.pkl"%("".join(map(str,tr)),who,tag)),"rb")); b=pickle.load(open(path("fr",tr,tag),"rb")); F=FitBox(b["F"]); Phi=b["Phi"]; R2=np.c_[R,np.asarray(FS)@STR.T]; R2=np.c_[R2,np.asarray(FS)@Phi.T] if len(Phi) else R2; sh=M["shell"]; Nr=len(sh)
    Nu=np.zeros((Nr,10)); Nu[np.arange(Nr),sh]=F.z; X0=np.load(OUT/"win0.npy",mmap_mode="r"); Nu=np.c_[Nu,R2.real*F.gsc[:,None],F.T]
    for r in out: Nu=np.c_[Nu,np.asarray(X0[BYR.index(r)],float)]
    n0=Nu.shape[1]; X=np.load(OUT/("win%d.npy"%seed),mmap_mode="r") if seed else X0; nr=NR; ca=np.array([[a[4] for a in moved(seed) if a[0]==r and a[2]=="CA"][0] for r in BYR])
    base=[Nu.astype(np.float32),X0[:,:,:NF].transpose(1,0,2).reshape(Nr,-1)]; full=np.concatenate(base+([X[:,:,:NF].transpose(1,0,2).reshape(Nr,-1)] if seed else [])+[X[:,:,NF:].transpose(1,0,2).reshape(Nr,-1)],1); nb=n0+nr*NF; iF0=n0+np.arange(nr*NF).reshape(nr,NF); iF=(nb if seed else n0)+np.arange(nr*NF).reshape(nr,NF); iS=(nb+(nr*NF if seed else 0))+np.arange(nr*NS_).reshape(nr,NS_); half=np.random.default_rng(8).random(Nr)<.5; ob=o["ob"]
    Pr=np.zeros((nb,nb)); Kin=np.linalg.inv(.08**2*KG+1e-6*np.eye(nr))
    for i in range(3): Pr[np.ix_(iF0[:,i],iF0[:,i])]=Kin; Pr[iF0[:,3+i],iF0[:,3+i]]=1/.1**2
    Pr[iF0[:,6],iF0[:,6]]=Pr[iF0[:,7],iF0[:,7]]=1/.2**2; res=[]
    for hh,s in enumerate((half&ob,~half&ob)):
        y,w=o["lo"][hh]; sw=np.sqrt(w[s]).astype(np.float32); A=np.c_[full[s],y[s]]*sw[:,None]; G=(A.T@A).astype(float); iy=len(G)-1; d2=np.diag(G)[:nb]; V=np.linalg.inv(G[:nb,:nb]+1e-6*np.diag(d2+1e-9)+.65*Pr); W_=G[:nb].T@(V@G[:nb]); v=(G[iy,iy]-W_[iy,iy])/(s.sum()-n0); r_=[]
        for k in range(nr):
            wn=list(range(max(0,k-h),min(nr,k+h+1))); c=ca[wn].mean(0); tr_=iF[wn][:,:6].ravel(); Lw=np.zeros((len(tr_),6))
            for j,r in enumerate(wn):
                Lw[6*j:6*j+3,:3]=np.eye(3); Lw[6*j+3:6*j+6,3:]=np.eye(3)
                for i in range(3): Lw[6*j:6*j+3,3+i]=.5*np.cross(np.eye(3)[i],ca[r]-c)
            sg=np.r_[tr_,iS[wn].ravel()]; ns=len(sg); sg=np.r_[sg,iF[wn][:,6:].ravel(),iy]; Q=G[np.ix_(sg,sg)]-W_[np.ix_(sg,sg)]; Z=np.zeros((len(sg),6+2*len(wn))); Z[:len(tr_),:6]=Lw; Z[ns:-1,6:]=np.eye(2*len(wn)); QZ=Q@Z; ZZ=Z.T@QZ; Q=Q-QZ@np.linalg.solve(ZZ+1e-4*np.diag(np.diag(ZZ)+1e-9),QZ.T); ii=np.r_[np.arange(ns),len(sg)-1]; Q=Q[np.ix_(ii,ii)]/v; Gs=(Q[:-1,:-1]+Q[:-1,:-1].T)/2; e,E=np.linalg.eigh(Gs); e=np.maximum(e,0); H=(E/(e+1))@E.T; r_.append((H@Q[:-1,-1],(E*e)@E.T,H))
        res.append(r_)
    z=[]
    for a,b_ in zip(*res):
        Gb=(a[1]+b_[1])/2; Ca,Cb=a[2]@a[1]@a[2],b_[2]@b_[1]@b_[2]; z.append(a[0]@Gb@b_[0]/np.sqrt(np.trace(Gb@Ca@Gb@Cb)+1e-12))
    z=np.array(z)
    if raw: return z
    return np.array([z[max(0,k-h):k+h+1].mean() for k in range(nr)])
if __name__=="__main__":
    tag=sys.argv[1]; M=prep(); R,U=nuis(M); FS=shifts(M); full=tuple(range(6)); lo=lambda n:tuple(x for x in full if x!=n); S={}; mu={"6BTA":(99,115),"5WC7":(97,99,115)}; f=OUT/("winmut2_%s.pkl"%tag)
    for m in MUT:
        for n in full: S[m,n,"raw"]=win(M,FS,R,lo(n),m,tag,0,raw=True); S[m,n,"out"]=win(M,FS,R,lo(n),m,tag,0,out=mu[m]); S[m,n,"outraw"]=win(M,FS,R,lo(n),m,tag,0,out=mu[m],raw=True)
        pickle.dump(S,open(f,"wb")); z=np.mean([S[m,n,"out"] for n in full],0); o=np.argsort(-z)[:14]; print(m,"mutated residues taken out:",[(BYR[i],round(float(z[i]),1)) for i in o]); z=np.mean([S[m,n,"raw"] for n in full],0); print("   single windows, centre residue:",[(r,round(float(z[BYR.index(r)]),1)) for r in range(95,102)],[(r,round(float(z[BYR.index(r)]),1)) for r in range(110,119)],flush=True)
    for n in full: S[WT6[n],n,"out"]=win(M,FS,R,lo(n),WT6[n],tag,0,out=(97,99,115)); z=S[WT6[n],n,"out"]; print(WT6[n],"max %.1f at %d"%(z.max(),BYR[z.argmax()]),flush=True)
    pickle.dump(S,open(f,"wb"))
    # control placements, same residues taken out
    for s in range(1,11):
        for m in MUT: S[m,2,"moved",s]=win(M,FS,R,lo(2),m,tag,s,out=mu[m]); print(m,"moved chain",s,"max %.1f"%S[m,2,"moved",s].max(),flush=True)
        pickle.dump(S,open(f,"wb"))
    print("DONE")
