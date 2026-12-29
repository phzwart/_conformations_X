"""A fourth, finer warp level at 7.07 A, continuing the sqrt(2) sequence, scored against the
three-level fit on the same held-out crystal folds.  Draw 0 only; KW=4 as in the existing fit."""
import os,sys; sys.path.insert(0,".")
os.environ.setdefault("KW","4")
import iw
iw.LEN=[20*2**(-l/2) for l in range(4)]           # 20, 14.14, 10, 7.07
import lrN as lr
from lrN import *
import time,pickle,numpy as np
from collections import Counter
D4=OUT/"lr4"; D4.mkdir(exist_ok=True); lr.DD=D4; iw.DD=D4
t0=time.time()
lab=lr.fields(0)[1]
print("four levels %s"%["%.2f"%r for r in iw.LEN],flush=True)
print("columns %d  %s  (%.0fs)"%(len(lab),dict(Counter(l[0]+" "+"AB"[int(l[1])] for l in lab)),time.time()-t0),flush=True)
def main():
    from multiprocessing import get_context
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(lr.jacw,[(n,[0]) for n in range(iw.N)],chunksize=1): pass
    print("derivative columns done %.0fs"%(time.time()-t0),flush=True)
    for k in (["all"]+list(range(6))):
        lr.run3((0,k)); print("fold",k,"done %.0fs"%(time.time()-t0),flush=True)
    print("four-level fit complete %.0fs"%(time.time()-t0),flush=True)

if __name__=="__main__":
    main()
