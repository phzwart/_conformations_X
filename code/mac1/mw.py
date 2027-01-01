"""Solvent that moves with the protein. As bf.py, with one change: every displacement column (rigid motion, stretch, warp) carries a solvent partner, the change of the solvent density when its edge is moved by the same field.
Solvent density = k_sol x mask smoothed by B_sol (soft edge). Its change is -grad(density).u, with u at a grid point from the nearest atoms of whichever copy lies closest. The mask of the fit leaves out the ordered waters, so its edge runs around them; they ride on the nearest protein atoms, as scatterers and as part of the mask. No new parameters."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import bf
from bf import *
DB=OUT/"bf"; DM=OUT/"mw"; DM.mkdir(exist_ok=True); BS=36.; _bf=bf.bfields
def bfields(d): z=np.load(DB/("S%d.npz"%d),allow_pickle=True); return z["B"],[tuple(x) for x in z["lab"].tolist()]
bf.bfields=bfields; bf.DD=DM; DD=DM
import scipy.sparse as sp
ORT=np.array(CELL.orth.mat.tolist()); FRC=np.array(CELL.frac.mat.tolist())
XW=np.array([w[4] for w in WAT]); X0_=np.array([a[4] for a in AT])
def maskgrid(X,spc=.3,W=None):
    st=gemmi.Structure(); st.cell=CELL; st.spacegroup_hm="P 43"; mo=gemmi.Model(1)
    for c in "AB":
        ch=gemmi.Chain(c); cur=None
        for i,a in enumerate(AT):
            if a[0]!=c: continue
            if cur is None or cur.seqid.num!=a[1]:
                if cur is not None: ch.add_residue(cur)
                cur=gemmi.Residue(); cur.name="ALA"; cur.seqid=gemmi.SeqId(a[1]," ")
            t=gemmi.Atom(); t.name=a[2]; t.element=gemmi.Element(a[3]); t.pos=gemmi.Position(*X[i]); t.b_iso=a[5]; t.occ=1; cur.add_atom(t)
        ch.add_residue(cur); mo.add_chain(ch)
    if W is not None:
        ch=gemmi.Chain("S")
        for i,a in enumerate(WAT): r=gemmi.Residue(); r.name="HOH"; r.seqid=gemmi.SeqId(i+1," "); t=gemmi.Atom(); t.name="O"; t.element=gemmi.Element("O"); t.pos=gemmi.Position(*W[i]); t.b_iso=a[5]; t.occ=a[6]; r.add_atom(t); ch.add_residue(r)
        mo.add_chain(ch)
    st.add_model(mo); st.setup_entities(); g=gemmi.FloatGrid(); g.setup_from(st,spacing=spc); gemmi.SolventMasker(gemmi.AtomicRadiiSet.Cctbx).put_mask_on_float_grid(g,st[0]); return np.array(g,copy=True)
def copies(X):
    fr=X@FRC.T; P=[];I=[];O=[]
    for o,s in enumerate(GO):
        w0=fr@(np.array(s.rot)/24).T+np.array(s.tran)/24; w0=w0-np.floor(w0)
        for t in np.ndindex(3,3,3): w=w0+np.array(t)-1; q=((w>-.12)&(w<1.12)).all(1); P.append(w[q]@ORT.T); I.append(np.where(q)[0]); O.append(np.full(q.sum(),o))
    return np.concatenate(P),np.concatenate(I),np.concatenate(O)
RO=np.array([ORT@(np.array(s.rot)/24)@FRC for s in GO])
def ride():
    """displacement of each water from its eight nearest protein atoms, symmetry copies included"""
    P,I,O=copies(X0_); f=XW@FRC.T; sh=np.floor(f); d,j=cKDTree(P).query((f-sh)@ORT.T,k=8); w=np.exp(-(d**2-d[:,:1]**2)/2/1.5**2); w/=w.sum(1,keepdims=True); L=np.zeros((3*len(XW),3*NA))
    for n in range(len(XW)):
        for m in range(8): L[3*n:3*n+3,3*I[j[n,m]]:3*I[j[n,m]]+3]+=w[n,m]*RO[O[j[n,m]]]
    return sp.csr_matrix(L)
def carrier(n=(144,144,64)):
    """sparse matrix: displacements of the atoms -> change of the smoothed solvent density on a grid"""
    X=np.r_[X0_,XW]; S=maskgrid(X0_,W=XW); k=[np.fft.fftfreq(m,1/m) for m in S.shape]; K=np.stack(np.meshgrid(*k,indexing="ij"),-1)@FRC; Sk=np.fft.fftn(S)/S.size*np.exp(-BS*(K**2).sum(-1)/4)
    ix=[np.r_[0:m//2,-(m//2-1):0] for m in n]; ix=[i[np.abs(i)<min(m//2,s//2)] for i,m,s in zip(ix,n,S.shape)]; sub=np.ix_(*ix); G=[]
    for a in range(3): z=np.zeros(n,complex); z[sub]=(2j*np.pi*K[...,a]*Sk)[sub]; G.append(np.fft.ifftn(z).real*np.prod(n))
    G=np.stack(G,-1).reshape(-1,3); mag=np.linalg.norm(G,axis=1); e=np.where(mag>1e-3*mag.max())[0]; gp=np.stack(np.meshgrid(*[np.arange(m)/m for m in n],indexing="ij"),-1).reshape(-1,3)[e]@ORT.T; fr=X@FRC.T; P=[];I=[];O=[]
    for o,s in enumerate(GO):
        w0=fr@(np.array(s.rot)/24).T+np.array(s.tran)/24; w0=w0-np.floor(w0)
        for t in np.ndindex(3,3,3): w=w0+np.array(t)-1; q=((w>-.08)&(w<1.08)).all(1); P.append(w[q]@ORT.T); I.append(np.where(q)[0]); O.append(np.full(q.sum(),o))
    P=np.concatenate(P);I=np.concatenate(I);O=np.concatenate(O); d,j=cKDTree(P).query(gp,k=8); w=np.exp(-(d**2-d[:,:1]**2)/2/1.5**2); w/=w.sum(1,keepdims=True); R=np.array([ORT@(np.array(s.rot)/24)@FRC for s in GO]); r=[];c=[];v=[]
    for m in range(8): g=-np.einsum("na,nab->nb",G[e],R[O[j[:,m]]])*w[:,m:m+1]; [ (r.append(np.arange(len(e))),c.append(I[j[:,m]]*3+a),v.append(g[:,a])) for a in range(3)]
    return sp.csr_matrix((np.concatenate(v),(np.concatenate(r),np.concatenate(c))),shape=(len(e),3*(NA+len(XW)))),e,n
def solvent_columns(d,test=False):
    """structure factors of the change, without the factor k_sol and with the smoothing BS included"""
    f=DM/("Q%d.npy"%d)
    if f.exists(): return np.load(f)
    M=prep(); H=M["hkl"]; A,e,n=carrier(); B=fields(d)[0]; Y=np.zeros((len(H),B.shape[1]),np.complex64); U=np.r_[B.astype(float),ride()@B.astype(float)]; D=np.asarray(A@U)
    for j in range(B.shape[1]):
        g=np.zeros(np.prod(n)); g[e]=D[:,j]; F=np.fft.fftn(g.reshape(n))/np.prod(n)*CELL.volume; Y[:,j]=np.conj(F[H[:,0],H[:,1],H[:,2]])
    # the waters as scatterers, in the frame of the reference
    q=1/M["dref"]**2/4; c=gemmi.Element("O").it92; ff=sum(a*np.exp(-b*q) for a,b in zip(c.a,c.b))+c.c; W_=np.zeros((len(H),3*len(XW)),np.complex64); hf=H.astype(float)
    for s_ in GO: h_=hf@(np.array(s_.rot)/24); g_=h_@FRC; ph=np.exp(2j*np.pi*(h_@(XW@FRC.T).T))*np.exp(2j*np.pi*(hf@(np.array(s_.tran)/24)))[:,None]; W_+=(2j*np.pi*g_[:,None,:]*ph[:,:,None]).reshape(len(H),-1).astype(np.complex64)
    W_*=np.repeat(np.array([w[6]*np.exp(-w[5]*q)*ff for w in WAT]).T,3,axis=1); np.save(DM/("W%d.npy"%d),(W_@U[3*NA:].astype(np.float32)).astype(np.complex64)); np.save(f,Y); return Y
def setup(d):
    M=prep(); la=fields(d)[1]; lab=la+bfields(d)[1]; Y=solvent_columns(d); u=np.conj(M["phase"])/np.sqrt(M["eps"]*M["Sig"]); q=1/M["dref"]**2/4; Y=(Y*u[:,None]).real.astype(np.float32); Wt=(np.load(DM/("W%d.npy"%d))*u[:,None]).real.astype(np.float32); J={}
    for n in range(N): z=np.load(OUT/"stage1"/(IDS[n]+".npz")); s=(float(z["k_sol"])*np.exp(-(float(z["b_sol"])-BS)*q)).astype(np.float32); J[n]=np.concatenate([np.load(D0/("J%d_%02d.npy"%(d,n)))+s[:,None]*Y+Wt,np.load(DB/("JB%d_%02d.npy"%(d,n)))],1)
    return lab,J
bf.setup=setup
def run5(job): return bf.run4(job)
if __name__=="__main__":
    from multiprocessing import get_context
    t0=time.time(); M=prep(); H=[tuple(h) for h in M["hkl"].tolist()]; q=1/M["dref"]**2/4; u=np.conj(M["phase"])/np.sqrt(M["eps"]*M["Sig"]); B,lab=fields(0); Y=solvent_columns(0); print("solvent columns %.0fs"%(time.time()-t0),flush=True); X0=np.array([a[4] for a in AT]); d=M["dref"]; JA=np.load(D0/"J0_00.npy")
    def sf(S): g=gemmi.FloatGrid(*S.shape); g.set_unit_cell(CELL); g.spacegroup=SG; np.array(g,copy=False)[...]=S; f=gemmi.transform_map_to_f_phi(g).prepare_asu_data(dmin=DMIN-.01); f=dict(zip(map(tuple,f.miller_array.tolist()),f.value_array)); return np.array([f[h] for h in H])*np.exp(-BS*q)
    L=ride(); F0=sf(maskgrid(X0,W=XW)); fm=M["fmask"]*np.exp(-BS*q); print("mask against the one in the fit: r %.4f, scale %.3f"%(abs(np.vdot(F0,fm))/np.linalg.norm(F0)/np.linalg.norm(fm),(np.vdot(F0,fm)/np.vdot(F0,F0)).real),flush=True); bands=(d>8,(d<=8)&(d>4),d<=4)
    for name,j in (("shift",0),("rotation",4),("stretch",6),("warp 20 A",14),("warp 14 A",60),("warp 10 A",150)):
        U=B[:,j].reshape(-1,3).astype(float); num=np.mean([(sf(maskgrid(X0+e*U,.25,XW+e*(L@U.ravel()).reshape(-1,3)))-sf(maskgrid(X0-e*U,.25,XW-e*(L@U.ravel()).reshape(-1,3))))/(2*e) for e in (.2,.3)],0); a=Y[:,j]; print("  %-10s recomputed mask against moving edge, agreement and slope at >8, 8-4, <4 A"%name,[(round(float(abs(np.vdot(num[m],a[m]))/np.linalg.norm(num[m])/np.linalg.norm(a[m])),2),round(float(np.vdot(a[m],num[m]).real/np.vdot(a[m],a[m]).real),2)) for m in bands],"| solvent over atoms",[round(float(np.linalg.norm(.35*(a*u).real[m])/np.linalg.norm(JA[m,j])),2) for m in bands],"waters over atoms",[round(float(np.linalg.norm((np.load(DM/"W0.npy")[:,j]*u).real[m])/np.linalg.norm(JA[m,j])),2) for m in bands],flush=True)
    # waters as scatterers against exact structure factors
    idp={c:(np.eye(3),np.zeros(3),np.zeros(3),0.) for c in "AB"}; Wk=np.load(DM/"W0.npy"); w0=list(WAT)
    for j in (0,60,300):
        R=[]
        for e in (.02,-.02): dx=e*(L@B[:,j].astype(float)).reshape(-1,3); WAT[:]=[(a[0],a[1],a[2],a[3],a[4]+dx[i],a[5],a[6]) for i,a in enumerate(w0)]; fc=fcalc(CELL,idp)[0]; R.append(np.array([fc[h] for h in H]))
        WAT[:]=w0; num=(R[0]-R[1])/.04; print("  waters, column",j,"agreement %.4f slope %.4f"%(abs(np.vdot(num,Wk[:,j]))/np.linalg.norm(num)/np.linalg.norm(Wk[:,j]),np.vdot(Wk[:,j],num).real/np.vdot(Wk[:,j],Wk[:,j]).real),flush=True)
    jobs=[(0,"all")]+[(0,k) for k in range(6)]
    if len(sys.argv)>1: sys.exit()
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(run5,jobs,chunksize=1): pass
    print("DONE %.0fs"%(time.time()-t0))
