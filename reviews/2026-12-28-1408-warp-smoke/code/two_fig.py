
import sys; sys.path.insert(0,".")
import c32; from c32 import *
from scipy.ndimage import map_coordinates
Q=pickle.load(open(DA/"two.pkl","rb")); R=Q["R"]["movement"]; L=prep(); L["U"]=L["U"]*0; M=hi2.high(); H=np.r_[L["hkl"],M["hkl"]].astype(np.int32); cen=np.r_[L["cen"],M["cen"]]; fs=np.r_[np.sqrt(L["eps"]*L["Sig"]),np.sqrt(M["eps"]*M["Sig"])]; ph=np.r_[L["phase"],M["phase"]]
gm=lambda v:np.array(gemmi.ComplexAsuData(CELL,SG,H,(v*np.where(cen,1.,2.)*fs*ph).astype(np.complex64)).transform_f_phi_to_map(sample_rate=3.5),copy=True)
at=lambda m,x:map_coordinates(m,(((x@FRC.T)%1)*np.array(m.shape)).T,order=1,mode="grid-wrap")
ii={k:[i for i,a in enumerate(AT) if a[0]=="A" and a[1]==k] for k in (3,4,5,105,106,107)}
for r in (3,4,5):
    for t in (105,106,107):
        a,b=X0_[ii[r]],X0_[ii[t]]; best=(1e9,)
        for g_,op in enumerate(GO):
            im=(b@FRC.T)@(np.array(op.rot)/24).T+np.array(op.tran)/24
            for tr in np.ndindex(5,5,5):
                x=(im+np.array(tr)-2)@ORT.T; dd=cKDTree(x).query(a)[0].min()
                if dd<best[0]: best=(dd,g_,tuple(np.array(tr)-2))
        print("A%d to A%d: within the molecule %.1f A; closest copy %.1f A by operator %d (%s), cell shift %s"%(r,t,cKDTree(b).query(a)[0].min(),best[0],best[1],list(GO)[best[1]].triplet(),best[2]))
pk=[p for p in Q["pk"] if p[1]>0]; X=np.array([p[0] for p in pk]); V=np.array([(lambda m:at(m,X)/1.50)(gm(R[:,n])) for n in range(N)]); nm=[i[-4:] for i in IDS]
for j,p in enumerate(pk): print("peak",p[3][0],"in waters: the two",V[TWO,j].round(2).tolist(),"the 32 mean %.2f sd %.2f range %.2f to %.2f"%(V[K32,j].mean(),V[K32,j].std(),V[K32,j].min(),V[K32,j].max()))
P=pickle.load(open(D32/"k33_d0_all.pkl","rb"))["F"]; labs,J=setup(0); F=FA_; vf=np.where(F.isr,.1**2,0.); vf[~F.isr]=F.vs; C=[]
for n in range(N): Jn=J[n]; X_=np.concatenate([Jn[:,F.fx[:24]],Jn[:,F.wi]@F.V[0].astype(np.float32),Jn[:,F.fx[24:25]],Jn[:,F.bi]@F.V[1].astype(np.float32)],1); _,Cs=coef(L,F.snap,n,X_,np.diag(np.r_[vf[:24],np.ones(3),vf[24],np.ones(3)]),0,np.zeros(len(X_),complex)); C.append(Cs[0][0])
C=np.array(C); s=C[K32].std(0); print("warp numbers of the two, no density in the model, in units of the 32",(C[TWO][:,24:27]/s[24:27]).round(1).tolist(),"B",(C[TWO][:,28:31]/s[28:31]).round(1).tolist(),"next largest in warp 2 and B 2",np.sort(abs(C[K32][:,25]/s[25]))[-2:].round(1).tolist(),np.sort(abs(C[K32][:,29]/s[29]))[-2:].round(1).tolist())
np.savez(DA/"fig2.npz",w=C[:,24:27]/s[24:27],b=C[:,28:31]/s[28:31],V=V,ids=np.array(nm),lab=np.array([p[3][0][0] for p in pk]))
