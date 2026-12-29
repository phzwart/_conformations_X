"""The series refitted without P0102 and P0113 (same model, points, levels and limits as mw.py). Job "all": 32 crystals, scored on the two; jobs 0-5: splits of the 32, scored on the crystals left out."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import mw; from mw import *
TWO=[i for i,x in enumerate(IDS) if x[-4:] in ("0102","0113")]; K32=[i for i in range(N) if i not in TWO]; F32=[[K32[j] for j in f] for f in np.array_split(np.random.default_rng(0).permutation(32),6)]; D32=OUT/"mw32"; D32.mkdir(exist_ok=True)
def r32(k):
    f=D32/("k33_d0_%s.pkl"%k)
    if f.exists(): return
    try:
        t0=time.time(); M=prep(); M["U"]=M["U"]*0; lab,J=setup(0); t,fx,wi,bi=mw.bf.rows(lab); mw.bf.LW=np.array([int(t[i][-1]) for i in wi]); mw.bf.LB=np.array([int(t[i][-1]) for i in bi]); te=TWO if k=="all" else F32[k]; tr=[i for i in K32 if i not in te]; F=mw.bf.fit4(M,J,lab,tr,log="32, %s"%k); print("fit",k,"%.0fs"%(time.time()-t0),flush=True); E={}
        for n in te: E[n]=mw.bf.layers4(M,F,n,J[n]); print(IDS[n],{a:round(v,4) for a,v in E[n].items()},flush=True)
        pickle.dump(dict(F=F,E=E,te=te,tr=tr,lab=lab),open(f,"wb"))
    except Exception: import traceback; print("FAILED",k,traceback.format_exc()[-1500:],flush=True)
if __name__=="__main__":
    from multiprocessing import get_context
    t0=time.time()
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(r32,["all"]+list(range(6)),chunksize=1): pass
    print("DONE %.0fs"%(time.time()-t0))
