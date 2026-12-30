
import sys; sys.path.insert(0,".")
import numpy as np
from ureares import *
from ureago import ZEL

def seq(v,q):
    """components called, stopping at the first that fails"""
    n=0
    for i in range(len(q)):
        if i<len(v) and v[i]>q[i]: n+=1
        else: break
    return n

REP=20
out={}
for plant in (False,True):
    tag="planted" if plant else "empty"
    nc=[];nd=[]
    for r in range(REP):
        o=one_mode(plant,seed=100+10*r+int(plant))
        nc.append(seq(o["vc"],o["q_c"])); nd.append(seq(o["vd"],o["q_d"]))
        if r==0:
            g,mp=synth(o["comp"],o["Xr"])
            out[tag+"_vc"]=o["vc"]; out[tag+"_vd"]=o["vd"]; out[tag+"_C"]=o["C"]
            out[tag+"_map"]=mp; out[tag+"_qc"]=o["q_c"]; out[tag+"_qd"]=o["q_d"]
            out[tag+"_M"]=o["M"]; out[tag+"_Xr"]=o["Xr"]
    nc=np.array(nc); nd=np.array(nd)
    out[tag+"_nc"]=nc; out[tag+"_nd"]=nd
    print("%-8s refined: median %d called, nonzero in %2d/%d | data: median %d called, nonzero in %2d/%d"%(
        tag,int(np.median(nc)),(nc>0).sum(),REP,int(np.median(nd)),(nd>0).sum(),REP),flush=True)
    print("         first-replicate shares  refined %s (95th %s)"%(np.round(out[tag+"_vc"],3).tolist(),np.round(out[tag+"_qc"][:4],3).tolist()))
    print("                                 data    %s (95th %s)"%(np.round(out[tag+"_vd"],4).tolist(),np.round(out[tag+"_qd"][:4],4).tolist()))
out["grid"]=g; out["X0"]=X0; out["W1"]=W1
np.savez("/root/claude-science-work/claude-042486f3/.cache/toy/fig1_single.npz",**out)
print("saved")
