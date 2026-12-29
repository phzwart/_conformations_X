"""Columns from 2.5 to 1.6 A for the frozen fields of the 32, and working values of all 34 crystals."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import hi2; from hi2 import *
from r32 import TWO,K32,D32
D1=HERE/"d1.6"; DA=D1/"all32"; (DA/"stage1").mkdir(parents=True,exist_ok=True)
for i in IDS:
    if not (DA/"stage1"/(i+".npz")).exists(): os.symlink(D1/"stage1"/(i+".npz"),DA/"stage1"/(i+".npz"))
P_=pickle.load(open(D32/"k33_d0_all.pkl","rb")); FA_=P_["F"]
def basis_all():
    B=fields(0)[0]; Bb=bfields(0)[0]; nd=B.shape[1]; F=FA_; return np.c_[B[:,F.fx[:24]],B[:,F.wi]@F.V[0].astype(np.float32)],np.c_[Bb[:,F.fx[24]-nd],Bb[:,F.bi-nd]@F.V[1].astype(np.float32)]
hi2.high=lambda:pickle.load(open(D1/"high.pkl","rb")); hi2.basis=basis_all; hi2.DH=DA
def c_(n): return hi2.cols(n)
if __name__=="__main__":
    from multiprocessing import get_context
    t0=time.time()
    with get_context("spawn").Pool(2) as p:
        for _ in p.imap(c_,range(N),chunksize=1): pass
    print("DONE columns %.0fs"%(time.time()-t0),flush=True)
