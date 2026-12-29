"""Is the extra density in P0102 and P0113 a DMSO or another small molecule? Whole-cell search: every rotation of a probe slid through the average difference map of the two (movement and B taken out, 20 to 1.6 A). Occupancy and z at every place that does not clash with protein. Waters may be displaced. Limit: the same search in maps with random signs."""
import sys; sys.path.insert(0,".")
import c32; from c32 import *
from multiprocessing import get_context
import scipy.ndimage as ndi
from scipy.spatial.transform import Rotation
Q=pickle.load(open(DA/"two.pkl","rb")); R=Q["R"]["movement"]; L=prep(); M=hi2.high(); H=np.r_[L["hkl"],M["hkl"]].astype(np.int32); cen=np.r_[L["cen"],M["cen"]]; fs=np.r_[np.sqrt(L["eps"]*L["Sig"]),np.sqrt(M["eps"]*M["Sig"])]; ph=np.r_[L["phase"],M["phase"]]
def gm(v): return np.array(gemmi.ComplexAsuData(CELL,SG,H,(v*np.where(cen,1.,2.)*fs*ph).astype(np.complex64)).transform_f_phi_to_map(sample_rate=2.6),copy=True)
SH=gm(np.ones(len(H))).shape; k=np.stack(np.meshgrid(*[np.fft.fftfreq(n,1/n) for n in SH],indexing="ij"),-1); S=k@FRC; s=np.linalg.norm(S,axis=-1); IN=(s>1/20)&(s<1/1.6); Sv=S[IN]; sv=s[IN]
FF={e:(sum(a*np.exp(-b*sv**2/4) for a,b in zip(gemmi.Element(e).it92.a,gemmi.Element(e).it92.b))+gemmi.Element(e).it92.c)*np.exp(-30*sv**2/4) for e in "CNOS"}
G_=np.stack(np.meshgrid(*[np.arange(a)/a for a in SH],indexing="ij"),-1).reshape(-1,3)@ORT.T; Pc,Ic,_=copies(X0_); dp=cKDTree(Pc).query(G_)[0].reshape(SH); FB=np.fft.fftn((dp<2.7).astype(np.float32))
PR={"water":(["O"],np.zeros((1,3))),
"DMSO":(list("SOCC"),np.array([[0,0,0],[0,0,1.50],[1.68,0,-.56],[-.42,1.62,-.56]])),
"benzene ring":(["C"]*6,np.array([[1.39*np.cos(a),1.39*np.sin(a),0] for a in np.arange(6)*np.pi/3])),
"purine":(list("NCNCCCNCN"),np.array([[1.17,.68,0],[1.2,-.66,0],[.05,-1.4,0],[-1.05,-.62,0],[-1.07,.76,0],[.1,1.45,0],[-2.37,1.22,0],[-3.1,.12,0],[-2.33,-1.02,0]])*1.0)}
def probe(el,x): x=x-x.mean(0); P=np.zeros(IN.sum(),complex); [P.__iadd__(FF[e]*np.exp(2j*np.pi*(Sv@q))) for e,q in zip(el,x)]; P_=np.zeros(SH,complex); P_[IN]=P; return P_,(abs(P)**2).sum()
def shell(x): x=x-x.mean(0); f=np.zeros(SH,complex); f[...]=sum(np.exp(2j*np.pi*(S@q)) for q in x); return f
NR_={"water":1,"DMSO":90,"benzene ring":40,"purine":90}
def job(a):
    name,seed,nmap,vs=a; el,x=PR[name]; rot=Rotation.random(NR_[name],random_state=5).as_matrix(); FM=[np.fft.fftn(gm(v))/np.prod(SH) for v in vs]; best=[np.full(SH,-9.,np.float32) for _ in vs]; arg=np.zeros(SH,np.int16)
    for j in range(seed,len(rot),2):
        y=(x-x.mean(0))@rot[j].T; P,pp=probe(el,y); bad=np.fft.ifftn(FB*np.conj(shell(-y))).real>.5 if name!="water" else dp<2.4
        for i,F_ in enumerate(FM):
            q=np.fft.ifftn(F_*np.conj(P)).real*np.prod(SH)/pp*CELL.volume; q[bad]=-9
            if i==0: arg[q>best[0]]=j
            np.maximum(best[i],q,out=best[i])
    return best,arg
if __name__=="__main__":
    t0=time.time(); av=R[:,TWO].mean(1); rg=np.random.default_rng(3); vs=[av]+[av*rg.choice([-1.,1.],len(av)) for _ in range(8)]+[R[:,n] for n in TWO]; ON={}
    regA=lambda c:np.array([a[4] for a in AT if a[0]==c and a[1] in (22,23,38,40,48,49,125,126,129,130,154,155,156,157)]); trA={c:cKDTree(copies(regA(c))[0]) for c in "AB"}; Wc,Iw,_=copies(XW); trw=cKDTree(Wc); trp=cKDTree(Pc); pk=[p for p in Q["pk"] if p[1]>0]
    def im(x): f=x@FRC.T; return np.array([((np.array(g.rot)/24)@f+np.array(g.tran)/24+np.array(t)-1)@ORT.T for g in GO for t in np.ndindex(3,3,3)])
    for name in PR:
        with get_context("spawn").Pool(2) as p: o=p.map(job,[(name,q,0,vs) for q in ((0,1) if NR_[name]>1 else (0,))])
        B=[np.maximum(o[0][0][i],o[-1][0][i]) for i in range(len(vs))]; ok=B[0]>-8; nl=[b[ok&(b>-8)].max() for b in B[1:9]]; lim=np.quantile(nl,.9); m=B[0]; mx=(m==ndi.maximum_filter(m,7,mode="wrap"))&(m>0); ix=np.argwhere(mx); v=m[mx]; od=np.argsort(-v); seen=[]; print("\n%s: occupancy needed to stand out %.3f (largest in 8 random maps %.3f); %.0fs"%(name,lim,max(nl),time.time()-t0),flush=True); cnt=0
        for q in od:
            x=(ix[q]/np.array(SH))@ORT.T; f=ix[q]/np.array(SH); imf=[(np.array(g.rot)/24)@f+np.array(g.tran)/24 for g in GO]
            if any((np.linalg.norm(((np.array(imf)-h+.5)%1-.5)@ORT.T,axis=1)<2.).any() for h in seen): continue
            seen.append(f); cnt+=1; d_,i_=trp.query(x); dw,iw=trw.query(x); I_=im(x); pd=min((np.linalg.norm(I_-p[0],axis=1).min(),p[3][0][0]) for p in pk); each=[float(B[9+j][tuple(ix[q])]) for j in (0,1)]; print("   occupancy %.3f %s | nearest atom %s%d %s %.1f A, HOH %d %.1f A | %.1f A from peak at %s | P0102 %.3f P0113 %.3f"%(v[q],"ABOVE" if v[q]>lim else "",AT[Ic[i_]][0],AT[Ic[i_]][1],AT[Ic[i_]][2],d_,WAT[Iw[iw]][1],dw,*pd,*each))
            if cnt>=8: break
        for c in "AB": d1=trA[c].query(G_)[0].reshape(SH); q=(d1<5)&ok; print("   ADP-ribose site of molecule",c,"best occupancy %.3f"%m[q].max(),"random maps",[round(float(b[q&(b>-8)].max()),3) for b in B[1:9]][:8])
        # how much of the local density does the probe take, at the pocket peak: compare probes with the same number of atoms free
        for p_ in pk: J=np.argwhere(np.ones(1));
    print("DONE %.0fs"%(time.time()-t0))
