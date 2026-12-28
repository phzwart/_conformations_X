import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from ijoint import *
from iwin import score_data
M,YW,Nu=score_data("fr"); F=np.array(shifts(M).real,float); half=np.random.default_rng(8).random(len(Nu))<.5; n0=Nu.shape[1]; J=np.eye(6)-1/6; g_={}
for m,(y,w) in enumerate(YW):
    for hh,s in enumerate((half,~half)):
        sw=np.sqrt(w[s]); A=np.c_[Nu,F][s]*sw[:,None]; G=A.T@A; g=A.T@(y[s]*sw); Q=np.linalg.solve(G[:n0,:n0]+1e-6*np.eye(n0)*np.trace(G[:n0,:n0])/n0,np.c_[G[:n0,n0:],g[:n0]]); Gs=G[n0:,n0:]-G[n0:,:n0]@Q[:,:-1]; g_[m,hh]=((Gs+Gs.T)/2,g[n0:]-G[n0:,:n0]@Q[:,-1],(((y[s]*sw)**2).sum()-g[:n0]@Q[:,-1])/s.sum())
Ca=P9.T@P9*.05**2+.05**2*np.kron(np.eye(3),np.ones((NR,NR)))+CW; W=[]
for hh in(0,1): W.append(J@np.array([Ca@np.linalg.solve(g_[m,hh][0]@Ca/g_[m,hh][2]+np.eye(3*NR),g_[m,hh][1]/g_[m,hh][2]) for m in range(6)]))
RIG=np.linalg.qr(np.r_[np.array([P9[3*i+j]-P9[3*j+i] for i,j in((0,1),(0,2),(1,2))]),PT].T)[0]; W=[x-(x@RIG)@RIG.T for x in W]; QS=np.linalg.qr((STR-(STR@RIG)@RIG.T).T)[0]
Ss=[(x@QS)@QS.T for x in W]; N=[pr(x) for x in W]; C=(N[0]@N[1].T+N[1]@N[0].T)/2; l,V=np.linalg.eigh(C); V=V[:,::-1]; l=l[::-1]; Nm=(N[0]+N[1])/2; Phi=V[:,:3].T@Nm; Phi=np.linalg.qr(Phi.T)[0].T; ms=lambda a,b:(a*b).sum(1)/NR; rt=lambda v:np.sign(v)*np.sqrt(abs(v))
print("eigenvalue shares",(l/l.sum()).round(2).tolist()); tab={"stretch":ms(*Ss)}
for k in range(3): tab["mode%d"%(k+1)]=(N[0]@Phi[k])*(N[1]@Phi[k])/NR
tab["own rest"]=ms(*N)-sum(tab["mode%d"%(k+1)] for k in range(3)); print("rms displacement in 0.001 A"); print("%-10s"%"",WT6)
for k,v in tab.items(): print("%-10s"%k,(1000*rt(v)).round(1).tolist())
print("amplitudes along modes (0.001 A rms), halves",[[(1000*(N[h]@Phi[k])/np.sqrt(NR)).round(1).tolist() for h in(0,1)] for k in range(2)])
# local action: gradient of the smooth field at every CA from the prior's own interpolation
Ki=np.linalg.inv(KG+1e-3*np.eye(NR)); dK=-(CA[:,None]-CA[None])/49*KG[...,None]
def grad(x): a=x.reshape(-1,3,NR)@Ki; return np.einsum("ncj,ijd->nicd",a,dK)      # crystal, residue, component, direction
D=[grad(x) for x in N]; dil=[np.trace(d,axis1=2,axis2=3) for d in D]; sy=[(d+d.transpose(0,1,3,2))/2 for d in D]; sh=[s-np.eye(3)*t[...,None,None]/3 for s,t in zip(sy,dil)]; ro=[(d-d.transpose(0,1,3,2))/2 for d in D]
z=lambda a:[(x.reshape(6,NR,-1)) for x in a]; loc=lambda a:(z(a)[0]*z(a)[1]).sum(-1)
print("local, rms per crystal: dilation %",(100*rt(loc(dil).mean(1))).round(3).tolist(),"shear %",(100*rt(loc(sh).mean(1))).round(3).tolist(),"rotation deg",np.degrees(rt(loc(ro).mean(1)/2)).round(3).tolist())
for n,a,s in(("dilation",dil,100),("shear",sh,100),("rotation",ro,57.3/np.sqrt(2))):
    p=loc(a).mean(0); o=np.argsort(-p)[:10]; print(n,"largest",[(BYR[i],round(float(s*rt(p[i])),3)) for i in o])
for k in range(2): r=np.sqrt((Phi[k].reshape(3,NR)**2).sum(0)*NR/ NR)*np.sqrt(NR); o=np.argsort(-r)[:12]; print("mode",k+1,"moves most (relative to its rms)",[(BYR[i],round(float(r[i]),1)) for i in sorted(o)])
pickle.dump(dict(tab=tab,Phi=Phi,N=N,byr=BYR,dil=loc(dil),sh=loc(sh),ro=loc(ro),S=Ss,V=V,l=l),open(OUT/"decomp.pkl","wb"))
