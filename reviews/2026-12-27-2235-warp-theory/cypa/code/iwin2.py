"""Sliding, stitched local PPCA. Every window (2h+1 residues) has its own rigid frame; what is left is change of shape inside the window.
Rules set before the run: windows of 3 residues, step 1 (7 as a check). Reflections are split in two halves; the covariance between crystals is formed ACROSS the halves, so measurement noise averages to zero.
Reference = the whole chain moved to random places/orientations in the cell and put through the same steps (largest value per moved chain = look-elsewhere line)."""
import os; os.environ.setdefault("OPENBLAS_NUM_THREADS","2")
import sys,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ilocal import *
from omit_scan import ring
import scipy.linalg as sl
from scipy.spatial.transform import Rotation
NF,NS=8,24
def chain_cols(M,ats_in,fn):
    f=OUT/fn
    if f.exists(): return np.load(f)
    H=M["hkl"].astype(float); cell=gemmi.UnitCell(*dat["3K0N"]["cell"]); O=np.array(cell.frac.mat.tolist()); q=1/M["dref"]**2/4; u=np.conj(M["phase"])/np.sqrt(M["eps"]*M["Sig"]); ff=lambda e:sum(a*np.exp(-b*q) for a,b in zip(gemmi.Element(e).it92.a,gemmi.Element(e).it92.b))+gemmi.Element(e).it92.c; FF={e:ff(e) for e in {a[3] for a in ats_in}|{"C"}}; ops=[(np.array(o.rot)/24,np.array(o.tran)/24) for o in GO]
    pre=[((H@R).astype(np.float32),np.exp(2j*np.pi*(H@t))*u,((H@R)@O).T) for R,t in ops]
    def pt(x,e,grad=True):
        fx=O@x; f0=0;d=0
        for hR,ph,k in pre:
            z=e*ph*np.exp(2j*np.pi*(hR@fx)); f0=f0+z.real
            if grad: d=d-2*np.pi*k*z.imag
        return f0,d
    byr={}; [byr.setdefault(a[0],[]).append(a) for a in ats_in]; X=np.zeros((len(byr),len(q),NF+NS),np.float32); I3=np.eye(3)
    for j,(r,ats) in enumerate(byr.items()):
        P={a[2]:a[4] for a in ats}; ca=P["CA"]; sc=[a for a in ats if a[2] not in("N","CA","C","O")]; cs=np.mean([a[4] for a in sc],0) if sc else ca
        for a in ats:
            e=FF[a[3]]*np.exp(-a[5]*q); f0,d=pt(a[4],e); 
            for i in range(3): X[j,:,i]+=.1*d[i]; X[j,:,3+i]+=.05*(np.cross(I3[i],a[4]-ca)[:,None]*d).sum(0)
            if a in sc:
                X[j,:,7]+=-q*f0*5
                for i in range(3): X[j,:,8+i]+=.1*d[i]; X[j,:,11+i]+=.1*(np.cross(I3[i],a[4]-cs)[:,None]*d).sum(0)
            else: X[j,:,6]+=-q*f0*5
        if sc and "N" in P and "CB" in P:
            Bm=np.mean([a[5] for a in ats]); far=max((a[4] for a in sc),key=lambda x:np.linalg.norm(x-ca)); e1=(far-ca)/np.linalg.norm(far-ca); v=np.cross(e1,P["N"]-ca); v/=np.linalg.norm(v); w=np.cross(e1,v); pts=[*ring(P["N"],ca,P["CB"])[::3]]+[far+1.5*s*d for d in(e1,v,w) for s in(1,-1)]
            for i,x in enumerate(pts[:18]): X[j,:,14+i]=.1*pt(x,FF["C"]*np.exp(-Bm*q),False)[0]
    np.save(f,X); return X
def moved(seed):
    if seed==0: return A0
    rng=np.random.default_rng(1000+seed); X=np.array([a[4] for a in A0]); c=X.mean(0); Q=Rotation.random(random_state=1000+seed).as_matrix(); cell=gemmi.UnitCell(*dat["3K0N"]["cell"]); sh=np.array(cell.orth.mat.tolist())@rng.random(3); return [tuple(a[:4])+((Q@(np.asarray(a[4])-c)+c+sh),)+tuple(a[5:]) for a in A0]
def score_data(lab):
    from ilocal_run import dev
    M=prep(); R,U=nuis(M); p=OUT/"fr"/("%s_012345_K0.pkl"%lab)
    if not p.exists(): job((lab,tuple(range(6)),(),0))
    fr=pickle.load(open(p,"rb")); Z=M["Zo"] if lab=="fr" else pickle.load(open(OUT/(lab+"_Z.pkl"),"rb"))["Z"]; YW=[dev(M,R,U,Z,fr,m,m) for m in range(6)]; z=fr["z"]; Nu=np.zeros((len(z),10)); Nu[np.arange(len(z)),M["shell"]]=z; return M,YW,np.c_[Nu,np.ones(len(z)),R.real]
def run(lab,seed,hs=(1,3),gp=0):
    t0=time.time(); M,YW,Nu=score_data(lab); byr=list(dict.fromkeys(a[0] for a in A0)); nr=len(byr); ca=np.array([[a[4] for a in moved(seed) if a[0]==r and a[2]=="CA"][0] for r in byr])
    ca0=np.array([[a[4] for a in A0 if a[0]==r and a[2]=='CA'][0] for r in byr]); X0=chain_cols(M,moved(0),"win0.npy"); X=chain_cols(M,moved(seed),"win%d.npy"%seed) if seed else X0; n0=Nu.shape[1]; Nr=len(Nu)
    base=[Nu.astype(np.float32),X0[:,:,:NF].transpose(1,0,2).reshape(Nr,-1)]; full=np.concatenate(base+([X[:,:,:NF].transpose(1,0,2).reshape(Nr,-1)] if seed else [])+[X[:,:,NF:].transpose(1,0,2).reshape(Nr,-1)],1); nb=n0+nr*NF; iF0=n0+np.arange(nr*NF).reshape(nr,NF); iF=(nb if seed else n0)+np.arange(nr*NF).reshape(nr,NF); iS=(nb+(nr*NF if seed else 0))+np.arange(nr*NS).reshape(nr,NS); half=np.random.default_rng(8).random(Nr)<.5
    D2=((ca0[:,None]-ca0[None])**2).sum(-1); Kin=np.linalg.inv(.25**2*np.exp(-D2/2/15**2)+1e-6*np.eye(nr)); Pr=np.zeros((nb,nb)); RES={h:{} for h in hs}
    for i in range(3): Pr[np.ix_(iF0[:,i],iF0[:,i])]=Kin; Pr[iF0[:,3+i],iF0[:,3+i]]=1/.1**2
    Pr[iF0[:,6],iF0[:,6]]=Pr[iF0[:,7],iF0[:,7]]=1/.2**2
    for m,(y,w) in enumerate(YW):
        for hh,s in enumerate((half,~half)):
            sw=np.sqrt(w[s]); A=np.c_[full[s],y[s].astype(np.float32)]*sw[:,None].astype(np.float32); G=(A.T@A).astype(np.float64); iy=G.shape[0]-1; d2=np.diag(G)[:nb]; V=np.linalg.inv(G[:nb,:nb]+(1e-4*np.diag(d2+1e-9) if not gp else 1e-6*np.diag(d2+1e-9)+.65*Pr)); VG=V@G[:nb]; W_=G[:nb].T@VG; v=(G[iy,iy]-W_[iy,iy])/(s.sum()-nb)
            for h in hs:
                for k in range(nr):
                    win=list(range(max(0,k-h),min(nr,k+h+1))); c=ca[win].mean(0); tr=iF[win][:,:6].ravel(); Lw=np.zeros((len(tr),6))
                    for j,r in enumerate(win):
                        Lw[6*j:6*j+3,:3]=np.eye(3); Lw[6*j+3:6*j+6,3:]=np.eye(3)
                        for i in range(3): Lw[6*j:6*j+3,3+i]=.5*np.cross(np.eye(3)[i],ca[r]-c)
                    sig=np.r_[tr,iS[win].ravel(),iy]; ns_=len(sig)-1
                    if seed or gp:
                        sig=np.r_[sig[:-1],iF[win][:,6:].ravel(),iy]; Q=G[np.ix_(sig,sig)]-W_[np.ix_(sig,sig)]; Z_=np.zeros((len(sig),6+2*len(win))); Z_[:len(tr),:6]=Lw; Z_[ns_:-1,6:]=np.eye(2*len(win))
                    else:
                        Gt=G[np.ix_(tr,sig)]; Vt=VG[np.ix_(tr,sig)]; Vtt=V[np.ix_(tr,tr)]; X1=Vt-Vtt@Gt; q1=Gt.T@Vt; BVB=W_[np.ix_(sig,sig)]-q1-q1.T+Gt.T@Vtt@Gt; Q=G[np.ix_(sig,sig)]-(BVB-X1.T@np.linalg.solve(Vtt,X1)); Z_=np.zeros((len(sig),6)); Z_[:len(tr)]=Lw
                    QZ=Q@Z_; ZZ=Z_.T@QZ; Q=Q-QZ@np.linalg.solve(ZZ+1e-4*np.diag(np.diag(ZZ)+1e-9),QZ.T); ii=np.r_[np.arange(ns_),len(sig)-1]; Q=Q[np.ix_(ii,ii)]/v; Gs=(Q[:-1,:-1]+Q[:-1,:-1].T)/2; e_,E_=np.linalg.eigh(Gs); Gs=(E_*np.maximum(e_,0))@E_.T; gs=Q[:-1,-1]; Hi=np.linalg.inv(Gs+np.eye(ns_)); RES[h][k,m,hh]=(Hi@gs,Gs,Hi@(E_*np.sqrt(np.maximum(e_,0))))
        print("gp" if gp else "free",lab,seed,"crystal",m,"%ds"%(time.time()-t0),"v",round(v,3),flush=True)
    out={}; J=np.eye(6)-1/6; rng=np.random.default_rng(3)
    for h in hs:
        o=[]
        for k in range(nr):
            B=[np.array([RES[h][k,m,hh][0] for m in range(6)]) for hh in(0,1)]; Gb=np.mean([RES[h][k,m,hh][1] for m in range(6) for hh in(0,1)],0); f=lambda a,b:J@((a@Gb@b.T+b@Gb@a.T)/2)@J; Mw=f(*B); ns=[]
            LL=[[RES[h][k,m,hh][2] for m in range(6)] for hh in(0,1)]; S_=[np.array([(LL[hh][m]@rng.normal(size=(len(Gb),200))).T for m in range(6)]).transpose(1,0,2) for hh in(0,1)]
            for a,b in zip(*S_): ns.append(f(a,b))
            ns=np.array(ns); o.append(dict(M=Mw,sd=np.trace(ns,axis1=1,axis2=2).std(),l1=np.linalg.eigvalsh(ns)[:,-1].std(),nM=ns.std(0),b=(B[0]+B[1])/2,win=[byr[r] for r in range(max(0,k-h),min(nr,k+h+1))]))
        out[h]=o
    pickle.dump((byr,out),open(OUT/("win_%s_%s_%d.pkl"%("gp" if gp else "free",lab,seed)),"wb")); print("saved",lab,seed,"%ds"%(time.time()-t0),flush=True)
if __name__=="__main__":
    f=OUT/"plant22_Z.pkl"
    if not f.exists():
        M=prep(); p=pickle.load(open(OUT/"plant.pkl","rb")); occ=pickle.load(open(OUT/"plant11_Z.pkl","rb"))["occ"]; occ=.30+2*(occ-.30); Z=M["Zo"].copy(); b=np.sqrt(np.maximum(Z,0))
        for n in range(6): Z[:,n]=M["Zo"][:,n]+np.abs(b[:,n]+occ[n]*p["u"])**2-b[:,n]**2
        pickle.dump(dict(Z=Z,occ=occ,pick=p["pick"]),open(f,"wb"))
    for a in sys.argv[1:]: g_,l,s=a.split(":"); run(l,int(s),(1,3) if s=="0" else (1,),int(g_=="gp"))
    print("DONE")
