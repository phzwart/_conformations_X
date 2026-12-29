
"""Joint fit (moving solvent, 3 warp + 3 B fields, density last) on all reflections and on the working set only; one Sobol draw."""
import os,sys,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import mw
from mw import *
import bf
def freeset():
    S=set()
    for d in IDS:
        m=gemmi.read_mtz_file(str(DATA/d/(d+"_original.mtz"))); m.ensure_asu(); a=np.array(m.array); j=m.column_labels().index("FreeR_flag"); S|={tuple(x) for x in a[a[:,j]==0][:,:3].astype(int).tolist()}
    return S
def cut(M,k): n=len(k); return {a:(b[k] if isinstance(b,np.ndarray) and b.ndim and b.shape[0]==n else b) for a,b in M.items()}
def go(which):
    f=OUT/("joint_%s.pkl"%which)
    if f.exists(): return
    try:
        t0=time.time(); M=prep(); M["U"]=M["U"]*0; S=freeset(); fr=np.array([tuple(h) in S for h in M["hkl"].astype(int).tolist()]); lab,J=mw.setup(0); k=np.ones(len(fr),bool) if which=="all" else ~fr
        F_=bf.fit4(cut(M,k),{n:J[n][k] for n in J},lab,list(range(N)),log=which); pickle.dump(dict(F=F_,lab=lab,k=k,fr=fr),open(f,"wb")); print(which,"fit %.0fs"%(time.time()-t0),"reflections",k.sum(),"free",fr.sum(),flush=True)
    except Exception: import traceback; print("FAILED",which,traceback.format_exc()[-2500:],flush=True)
def stj(n): iw_jac((n,[0])); bfm.bjac((n,[0]))
if __name__=="__main__":
    from multiprocessing import get_context
    import lr; t0=time.time(); P=get_context("spawn").Pool
    with P(2) as p: [None for _ in p.imap(stage1,IDS)]
    print("stage 1 %.0fs"%(time.time()-t0),flush=True); M=prep(); fields(0); print("reflections",len(M["ec"]),"%.0fs"%(time.time()-t0),flush=True)
    r=subprocess_run=__import__("subprocess").run([sys.executable,str(HERE/"deriv.py")]); print("derivatives",r.returncode,"%.0fs"%(time.time()-t0),flush=True)
    mw.solvent_columns(0); print("solvent %.0fs"%(time.time()-t0),flush=True)
    with P(1) as p: [None for _ in p.imap(go,["work"])]
    print("DONE %.0fs"%(time.time()-t0),flush=True)
