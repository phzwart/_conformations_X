"""Does a PanDDA-negative crystal show its own compound? Pose from a crystal where it bound, scored against every crystal at that same pose, each divided by its own base level."""
import sys; sys.path.insert(0,".")
import low1; from low1 import *
from scipy.ndimage import gaussian_filter
HITS=["1908","2385","0604","2074","1864","1913","1936","0577"]; B=base(); O=pickle.load(open(LO/"nohit.pkl","rb")); sel=[d for d in json.load(open(LO/"nohit.json")) if d in O]; S0,_=pickle.load(open(LO/"stein.pkl","rb")); f_=np.where(cen,1.,.5); nm=[i[-4:] for i in IDS[:34]]
S={x:{k:v*f_ for k,v in q.items()} for x,q in S0.items()}; S.update({d[-4:]:{k:v*f_ for k,v in O[d]["S"].items()} for d in sel}); NEW=[d[-4:] for d in sel]; T=json.load(open("gahbauer_tables.json")); tab={d["A"]:d for d in T["3. X-ray_all_datasets"][2:] if d.get("A")}; lt=[d for d in T["4. ligand_summary"][2:] if d.get("AC")]
mp={x:gm(S[x]["movement"],2.5).astype(np.float32) for x in S}; rm={x:float(m.std()) for x,m in mp.items()}; ALL=nm+NEW+HITS
# local base level: rms over the 34 DMSO crystals at the pose, and each crystal's own map scale
out={}
for d in sel:
    x=d[-4:]
    for e in [q for q in lt if q["B"]==tab[d]["B"]]:
        for g in ligand("pose_"+e["AC"]):
            full=at(gm(column(g["el"],g["x"],g["B"]),2.5),g["x"]).mean(); v={y:float(at(mp[y],g["x"]).mean())/full for y in ALL}; dm=np.array([v[y] for y in nm]); sc={y:rm[y]/np.median([rm[q] for q in nm if q not in("0102","0113")]) for y in ALL}
            z={y:(v[y]-dm.mean())/(dm.std()*sc[y]) for y in ALL}; oth=sorted([(round(z[y],1),y) for y in NEW+HITS if y!=x],reverse=True)[:3]
            k=(x,e["AC"],g["ch"]); out[k]=dict(occ=v[x],z=z[x],base=dm.std()*sc[x],zn=[z[y] for y in NEW if y!=x],v=v,full=full,x=g["x"],bdc=float(e["I"]))
            print("P%s, compound %s, pose of %s molecule %s (1-BDC %.2f): occupancy %.3f | against the 34 DMSO %+.1f sd | its own base level there %.3f -> %+.1f | next highest of the other crystals %s"%(x,e["B"],e["AC"],g["ch"],float(e["I"]),v[x],(v[x]-dm.mean())/dm.std(),dm.std()*sc[x],z[x],oth),flush=True)
# the same pose in all 20: how often does an unrelated crystal reach it
zz=np.array([q for k,v in out.items() for q in v["zn"]]); print("\nunrelated crystals at these %d poses: %d values, median %+.1f, 95%% %+.1f, largest %+.1f"%(len(out),len(zz),np.median(zz),np.quantile(zz,.95),zz.max()))
print("own compound: ",[(k[0],round(v["z"],1)) for k,v in sorted(out.items(),key=lambda q:-q[1]["z"])])
# blind: is the pose where the blind search points?
for k,v in sorted(out.items(),key=lambda q:-q[1]["z"]):
    if v["z"]<4: continue
    x=k[0]; m=mp[x]; SH=m.shape; vox=np.array([CELL.a,CELL.b,CELL.c])/SH; G_=np.stack(np.meshgrid(*[np.arange(a)/a for a in SH],indexing="ij"),-1).reshape(-1,3)@ORT.T; free=trp.query(G_)[0].reshape(SH)>1.8
    A=np.array([gaussian_filter(mp[y],1./vox,mode="wrap")/rm[y] for y in nm]); z=np.where(free,(gaussian_filter(m,1./vox,mode="wrap")/rm[x]-A.mean(0))/np.maximum(A.std(0,ddof=1),np.median(A.std(0,ddof=1)[free])*.7),-99)
    lt_=cKDTree(copies(v["x"])[0]); dd=lt_.query(G_)[0].reshape(SH); i=np.unravel_index(z.argmax(),SH); p=(np.array(i)/np.array(SH))@ORT.T; print("P%s blind: strongest %.1f at %.1f A from the pose; on the pose %.1f; occupancy of the atoms individually %s"%(x,z[i],lt_.query(inb(p[None])[0])[0],float(np.where((dd<1.)&free,z,-99).max()),np.round(at(mp[x],v["x"])/v["full"],2).tolist()))
pickle.dump(out,open(LO/"own.pkl","wb")); print("DONE")
