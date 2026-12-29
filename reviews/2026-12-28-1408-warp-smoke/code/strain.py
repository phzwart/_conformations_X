"""The cell follows from the geometry, not the other way round. So: how much of each crystal's lattice strain does the molecule itself take up, and is the warp the non-affine part of that same response?
Best-fit affine strain of the fitted displacement per molecule, rotated into the crystal frame, against the measured cell. Then: how much of the warp is predicted by the measured strain alone, left one crystal out."""
import sys; sys.path.insert(0,".")
import mix; from mix import *
F=pickle.load(open(DX/"fit62.pkl","rb"))["F"]; lab=pickle.load(open(DX/"fit62.pkl","rb"))["lab"]
B=lr.fields(0)[0]; nd=B.shape[1]; t_,fx,wi,bi=bf.rows(lab)
X0=np.array([a[4] for a in AT]); AC_=np.array(["AB".index(a[0]) for a in AT])
cells=np.array([np.load(OUT/"stage1"/(d+".npz"))["cell"] for d in IDS_MIX]); aref,cref=CELL.a,CELL.c
print("reference cell a %.2f c %.2f | measured a %.2f to %.2f, c %.2f to %.2f"%(aref,cref,cells[:,0].min(),cells[:,0].max(),cells[:,2].min(),cells[:,2].max()))
EA=np.zeros((NM,2)); EM=np.zeros((NM,2,3,3)); AF=np.zeros((NM,2)); NA_=np.zeros((NM,2))
for n,d in enumerate(IDS_MIX):
    u=(B@F.c[n][:nd]).reshape(-1,3)                       # displacement in the reference frame
    _,P=place(d)
    for m,ch in enumerate("AB"):
        i=np.where(AC_==m)[0]; x=X0[i]-X0[i].mean(0); uu=u[i]-u[i].mean(0)
        E=np.linalg.lstsq(x,uu,rcond=None)[0].T           # u = E x
        Rm=P[ch][0]; Ec=Rm@E@Rm.T; Ec=.5*(Ec+Ec.T); EM[n,m]=Ec
        AF[n,m]=np.sqrt((( x@E.T)**2).sum(1).mean()); NA_[n,m]=np.sqrt(((uu-x@E.T)**2).sum(1).mean())
    EA[n]=[cells[n,0]/aref-1,cells[n,2]/cref-1]
ea,ec=EA[:,0],EA[:,1]; ma=EM[:,:,0,0].mean(1)*.5+EM[:,:,1,1].mean(1)*.5; mc=EM[:,:,2,2].mean(1)
print("\nlattice strain against the molecule's own affine strain, over 62 crystals")
for nm,l,mm in (("along a and b",ea,ma),("along c",ec,mc)):
    k=np.polyfit(l,mm,1); r=np.corrcoef(l,mm)[0,1]; print("  %-14s lattice %+.4f to %+.4f | molecule takes up %.2f of it (r %.2f)"%(nm,l.min(),l.max(),k[0],r))
print("  cross terms: molecule strain along c against lattice strain along a, slope %.2f; along a against lattice c, slope %.2f"%(np.polyfit(ea,mc,1)[0],np.polyfit(ec,ma,1)[0]))
print("\nsize of the fitted displacement, rms per atom: affine part %.3f A, the rest %.3f A"%(AF.mean(),NA_.mean()))
print("  the non-affine part against lattice strain along c, rank r %.2f"%(np.corrcoef(ec,NA_.mean(1))[0,1]))
# can the measured strain drive the warp? leave one crystal out
W=np.asarray(F.al); Z=np.c_[np.ones(NM),ea,ec]
def loo(Y,Xd):
    p=np.zeros_like(Y)
    for n in range(len(Y)):
        k=np.arange(len(Y))!=n; b=np.linalg.lstsq(Xd[k],Y[k],rcond=None)[0]; p[n]=Xd[n]@b
    return 1-((Y-p)**2).sum(0)/((Y-Y.mean(0))**2).sum(0)
print("\nwarp numbers predicted by the measured cell alone, one crystal left out each time: R2 %s"%np.round(loo(W,Z),2).tolist())
print("  same for the B-field numbers %s, for rigid and stretch %s"%(np.round(loo(np.asarray(F.be),Z),2).tolist(),np.round(loo(np.asarray(F.c)[:,fx[:24]],Z),2).mean().round(2)))
print("  with the strain squared as well: warp R2 %s"%np.round(loo(W,np.c_[Z,ea**2,ec**2,ea*ec]),2).tolist())
# what is left once the strain-driven part is taken out: does the ligand contrast change?
R=W-np.c_[np.ones(NM),ea,ec]@np.linalg.lstsq(np.c_[np.ones(NM),ea,ec],W,rcond=None)[0]
sub=np.where((GRP=="ligand")|(GRP=="soaked"))[0]; isl=GRP[sub]=="ligand"
def T2(Y,k):
    A=Y[k]; Bb=Y[~k]; d=A.mean(0)-Bb.mean(0); S=((len(A)-1)*np.cov(A.T,ddof=1)+(len(Bb)-1)*np.cov(Bb.T,ddof=1))/(len(A)+len(Bb)-2)
    return float(len(A)*len(Bb)/(len(A)+len(Bb))*d@np.linalg.solve(np.atleast_2d(S),d))
rg=np.random.default_rng(2); t=T2(R[sub],isl); p=float(np.mean([T2(R[sub],rg.permutation(isl))>=t for _ in range(5000)]))
print("\nligand against soaked on what the strain does not explain: T2 %.2f p %.3f"%(t,p))
pickle.dump(dict(EA=EA,EM=EM,AF=AF,NA=NA_),open(DX/"strain.pkl","wb")); print("DONE")
