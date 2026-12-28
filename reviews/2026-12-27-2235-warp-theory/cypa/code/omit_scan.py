"""Sliding three-residue omit, C-gamma scan of the middle residue, six wild-type crystals.
RULES FIXED BEFORE ANY RESULT WAS SEEN (2026-12-27):
 1 windows r-1,r,r+1 sliding by one; only r is read. Model minus window; solvent mask and scales of the full model kept (phridge omit convention);
   sigma_A lowered for the omitted scattering; posterior (intensity likelihood) coefficient divided by the shell Stein response.
 2 ring: 36 chi1 angles, a point 1.53 A from CB at 111.1 deg, from N, CA, CB of the fixed model. Same ring for every residue type with a chi1 (no Ala, Gly, Pro).
 3 ring points closer than 1.2 A to the residue's own modelled atoms are not scored.
 4 the same calculation on noise-free data from the single-conformer model is subtracted, scaled by the ratio of observed to simulated density at the main position.
 5 score = largest mean excess over the six crystals. Null = same score on 20 decoy rings per window: random placements >=1.6 A from every model atom, >=1.5 A from any deposited water, within 4 A of the protein, scored on the same angles.
 6 look-elsewhere: threshold = 95th percentile of the maximum over all residues, one decoy ring per window per pseudo-scan.
 7 no residue list enters. 
"""
import os; os.environ["OMP_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from iseries import *
import torch; torch.set_num_threads(1)
BYR={}; [BYR.setdefault(a[0],[]).append(a) for a in A0]; RES=sorted(BYR); NOCHI=("ALA","GLY","PRO"); XYZ=np.array([a[4] for a in A0])
def ring(n,ca,cb,b=1.53,ang=111.1):
    u=(cb-ca)/np.linalg.norm(cb-ca); v=n-ca; v=v-(v@u)*u; v/=np.linalg.norm(v); w=np.cross(u,v); th=np.radians(180-ang); c=np.radians(np.arange(0,360,10)); return cb+b*(np.cos(th)*u+np.sin(th)*(np.cos(c)[:,None]*v+np.sin(c)[:,None]*w))
def geometry():
    f=OUT/"rings.pkl"
    if f.exists(): return pickle.load(open(f,"rb"))
    # waters of the six deposited models, brought into the model frame
    W=[]
    for p in WT6:
        st=gemmi.read_structure(str(HERE/"rcsb_pdb"/(p+".pdb"))); R,pc,q=dat[p]["place"]; cell=gemmi.UnitCell(*dat[p]["cell"])
        for ch in st[0]:
            for r in ch:
                if r.name in("HOH","DOD"):
                    for a in r:
                        x=np.array(a.pos.tolist()); W.append((x-q)@R.T+pc)
    W=np.array(W); cell=gemmi.UnitCell(*dat["3K0N"]["cell"]); O=np.array(cell.frac.mat.tolist()); Oi=np.array(cell.orth.mat.tolist())
    def images(P):
        o=[]; f=P@O.T
        for op in GO:
            R=np.array(op.rot)/24; t=np.array(op.tran)/24; g=f@R.T+t
            for i in(-1,0,1):
                for j in(-1,0,1):
                    for k in(-1,0,1): o.append((g+[i,j,k])@Oi.T)
        o=np.concatenate(o); lo,hi=XYZ.min(0)-8,XYZ.max(0)+8; return o[((o>lo)&(o<hi)).all(1)]
    from scipy.spatial import cKDTree
    TA,TW=cKDTree(images(XYZ)),cKDTree(images(W)); rng=np.random.default_rng(0); G={}
    for r in RES:
        P={a[2]:a[4] for a in BYR[r]}; nm=BYR[r][0][1]
        if nm in NOCHI or not all(k in P for k in("N","CA","CB")): continue
        X=ring(P["N"],P["CA"],P["CB"]); own=np.array([a[4] for a in BYR[r] if a[2] not in("N","CA","C","O","CB")]); ok=np.linalg.norm(X[:,None]-own[None],axis=2).min(1)>=1.2
        g=[a for a in BYR[r] if a[2] in("CG","OG","SG","CG1","OG1")]; main=g[0][4]; dec=[]; c0=P["CB"]
        while len(dec)<20:
            Q=np.linalg.qr(rng.normal(size=(3,3)))[0]; Q*=np.sign(np.linalg.det(Q)); Y=(X-c0)@Q+c0+rng.normal(size=3)*5
            if TA.query(Y)[0].min()>=1.6 and TW.query(Y)[0].min()>=1.5 and TA.query(Y)[0].max()<=4.0: dec.append(Y)
        G[r]=dict(name=nm,ring=X,ok=ok,main=main,dec=np.array(dec))
    pickle.dump(G,open(f,"wb")); return G
def ffs(q): return {e:sum(a*np.exp(-b*q) for a,b in zip(gemmi.Element(e).it92.a,gemmi.Element(e).it92.b))+gemmi.Element(e).it92.c for e in {a[3] for a in A0}}
def crystal(p):
    f=OUT/("omit_%s.pkl"%p)
    if f.exists(): return
    from phridge.contrib.intensity_ll.maps import posterior_moments
    from phridge.contrib.intensity_ll.stein import stein_response
    from phridge.contrib.intensity_ll.omit_windows import effective_sigma_a
    G=geometry(); z=np.load(OUT/"stage1"/(p+".npz")); H=z["hkl"].astype(int); s2=1/z["d"]**2; q=s2/4; eps,cen,sh=z["eps"],z["cen"],z["shell"]; cell=gemmi.UnitCell(*z["cell"]); O=np.array(cell.frac.mat.tolist()); R_,pc,q0=dat[p]["place"]; mv=lambda x:(np.asarray(x)-pc)@R_+q0; FF=ffs(q)
    Gs=z["G"]; sw=z["sw"]; solv=z["k_sol"]*np.exp(-z["b_sol"]*q)*z["fmask"]; full=z["fc"]+solv; sA=z["sigma_a_shell"][sh]; root=np.sqrt(eps*sw); T=torch.as_tensor
    ops=[(H@(np.array(o.rot)/24),np.exp(2j*np.pi*(H@(np.array(o.tran)/24)))) for o in GO]
    pr={}; sq={}
    for r in RES:
        s=0; e2=0
        for a in BYR[r]:
            e=FF[a[3]]*np.exp(-a[5]*q); fx=O@mv(a[4]); s=s+e*sum(np.exp(2j*np.pi*(h@fx))*t for h,t in ops); e2=e2+4*e*e
        pr[r]=s; sq[r]=e2
    tot=sum(sq.values()); Zo=z["I"]/(eps*sw); sZ=np.maximum(z["sI"]/(eps*sw),1e-6); Zs=np.abs(Gs*full)**2/(eps*sw)
    ec0=np.abs(Gs*full)/root; sam=effective_sigma_a(sA,np.ones(len(q)),np.full(len(q),3/163.)); Rr=stein_response(T(ec0),T(sam),T(sZ),T(cen),sh,n_draws=6).response.numpy()
    nd=np.zeros(3)
    def fmap(c):
        m=gemmi.Mtz(with_base=True); m.spacegroup=SG; m.set_cell_for_all(cell); m.add_dataset("x"); m.add_column("F","F"); m.add_column("P","P"); m.set_data(np.c_[H.astype(float),abs(c),np.degrees(np.angle(c))].astype(np.float32)); return m.transform_f_phi_to_map("F","P",sample_rate=3.0)
    val=lambda g,X:np.array([g.interpolate_value(gemmi.Position(*x)) for x in mv(np.reshape(X,(-1,3)))])
    out={}; t0=time.time()
    for r in G:
        win=[x for x in(r-1,r,r+1) if x in pr]; fo=full-sum(pr[x] for x in win); ph=fo/np.maximum(abs(fo),1e-9); ec=np.abs(Gs*fo)/root; sa=effective_sigma_a(sA,np.ones(len(q)),sum(sq[x] for x in win)/tot); pts=np.concatenate([G[r]["ring"],G[r]["main"][None],G[r]["dec"].reshape(-1,3)]); o=[]
        for Z in(Zo,Zs):
            c=posterior_moments(T(ec),T(sa),T(Z),T(sZ),T(cen)).Em_mean.numpy()-sa*ec
            o.append(val(fmap(c/Rr*root/Gs*ph),pts).astype(np.float32))
        out[r]=o
        if len(out)%25==0: print(p,len(out),"%.0fs"%(time.time()-t0),flush=True)
    pickle.dump((out,Rr),open(f,"wb")); print(p,"done %.0fs"%(time.time()-t0),flush=True)
if __name__=="__main__":
    G=geometry(); print("side chains",len(G),flush=True)
    from multiprocessing import get_context
    with get_context("spawn").Pool(2) as pool:
        for _ in pool.imap(crystal,WT6,chunksize=1): pass
    print("DONE")
