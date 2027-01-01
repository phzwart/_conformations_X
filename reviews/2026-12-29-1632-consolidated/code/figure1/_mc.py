
import sys; sys.path.insert(0,".")
import numpy as np, pickle
from urea import svec
from ureago import X0, CELL, H, derivs
from ureares import Iof, rigid_basis, shares, iso95, REF_OFF, synth
DCUT=2.2; NSET=1000; NC=4
S=svec(H); dsp=1.0/np.linalg.norm(S,axis=1); MASK=dsp>=DCUT; nref=int(MASK.sum())
V0=pickle.load(open("blend_design.pkl","rb"))["V0"]
Rg=rigid_basis(X0); Pr=np.eye(8)-Rg@Rg.T
rms_of=lambda v: float(np.sqrt((v.reshape(4,2)**2).sum(1).mean()))
cs=lambda a,b: float(abs(a@b)/(np.linalg.norm(a)*np.linalg.norm(b)+1e-30))
I0=Iof(X0); s=I0[MASK].mean()/3.0
JI,_=derivs(CELL); JI=JI[MASK]
q_d=iso95(NSET,nref)
def seq(v,q):
    n=0
    for i in range(len(q)):
        if i<len(v) and v[i]>q[i]: n+=1
        else: break
    return n
out={}
print("%6s | %6s | %s"%("planted","called","component shares, rms coefficients and cos to the planted motion"))
for AMP in (0.0,0.05,0.10,0.20,0.40):
    rng=np.random.default_rng(2000)
    Xr=X0+rng.normal(0,REF_OFF,(4,2))
    a=rng.normal(0,AMP/rms_of(V0),NSET) if AMP>0 else np.zeros(NSET)
    Iobs=np.array([Iof(X0+(a[i]*V0).reshape(4,2))[MASK]+rng.normal(0,s,nref) for i in range(NSET)])
    Yd=(Iobs-Iof(Xr)[MASK])/s; vd,Yc=shares(Yd)
    u2,s2,vt2=np.linalg.svd(Yc,full_matrices=False)
    maps=[]; coefs=[]; coss=[]
    for k in range(NC):
        amp=s2[k]/np.sqrt(len(Yc)); coefs.append(amp)
        full=np.zeros(len(H)); full[MASK]=vt2[k]*amp
        g,mp=synth(full,Xr); maps.append(mp)
        coss.append(cs((JI/s).T@vt2[k],V0))
    out["%.2f"%AMP]=dict(maps=np.array(maps),shares=vd[:NC],coefs=np.array(coefs),
                         coss=np.array(coss),called=seq(vd,q_d))
    print(" %5.2f  |  %4d  | shares %s  coef %s  cos %s"%(AMP,seq(vd,q_d),
        np.round(vd[:NC],4).tolist(),np.round(coefs,3).tolist(),np.round(coss,3).tolist()))
out["grid"]=g; out["thresh"]=q_d[:NC]
print("\nisotropic/Tracy-Widom thresholds for components 1..%d: %s"%(NC,np.round(q_d[:NC],4).tolist()))
pickle.dump(out,open("map_components.pkl","wb")); print("saved map_components.pkl")
