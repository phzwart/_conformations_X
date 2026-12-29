import sys; sys.path.insert(0,".")
import low1; from low1 import *
from scipy.spatial.transform import Rotation
STG=NB; B=base(); NM=[i[-4:] for i in IDS[:34]]
def ref():
    """maps of the 34 DMSO crystals at every stage"""
    f=LO/"ref34.pkl"
    if f.exists(): return pickle.load(open(f,"rb"))
    IDS[34:]=[]; o={s:[] for s in STG}; ft=[]
    for n in range(34):
        fi,R=residuals(B,n,B["P"][n],dict(np.load(DA/("K%02d.npz"%n)))); ft.append(fi); [o[s].append(R[s]) for s in STG]
    o={s:np.array(v).T for s,v in o.items()}; pickle.dump((o,ft),open(f,"wb"),protocol=4); return o,ft
R34,F34=ref(); WTS={s:(1/np.array([np.mean(R34[s][sh==q][:,K32]**2) for q in range(2*NS)])[sh])*np.where(cen,1,2) for s in STG}
def run(d,rg):
    s_=d[-4:]; print("\n"+"="*20,d); p=LO/d/(d+"_original.mtz"); print("setting: as is, swapped",np.round(reindex(d,p),3)); Xn,kh=new(d,LO); fits,R=residuals(B,34,Xn,kh); c,a,_=fits["density"]
    sd=lambda i:np.array([F34[n]["density"][0][i] for n in K32]).std(0); mu=lambda i:np.array([F34[n]["density"][0][i] for n in K32]).mean(0); A32=np.array([F34[n]["density"][1] for n in K32])
    print("place in the series, spreads of the 32: warp",((c[24:27]-mu(slice(24,27)))/sd(slice(24,27))).round(1).tolist(),"B",((c[28:31]-mu(slice(28,31)))/sd(slice(28,31))).round(1).tolist(),"density",((a-A32.mean(0))/A32.std(0)).round(1).tolist(),"rigid and stretch, largest",round(float((abs(c[:24]-mu(slice(0,24)))/sd(slice(0,24))).max()),1))
    b0=fits["scale"][2].mean(); b32=lambda s:np.array([1-F34[n][s][2].mean()/F34[n]["scale"][2].mean() for n in K32]); print("share of the difference from the common structure explained to 2.5 A:",{s:"%.2f (32: %.2f)"%(1-fits[s][2].mean()/b0,np.median(b32(s))) for s in STG[1:]},"| total difference against the median of the 32: %.2f"%(b0/np.median([F34[n]["scale"][2].mean() for n in K32])))
    G=ligand(d); print("ligand",[(g["name"],"molecule",g["ch"],len(g["el"]),"atoms, occupancy in the file %.2f"%g["occ"],"B %.0f"%g["B"].mean(),"placed to %.2f A"%g["fit"]) for g in G]); XL=np.concatenate([g["x"] for g in G]); lt=cKDTree(copies(XL)[0]); out={}
    # blind peaks
    for s in ("scale","movement","density"):
        lim,pk=peaks(R[s],rg); on=[(j+1,q) for j,q in enumerate(pk) if lt.query(inb(q[0][None])[0])[0]<1.5]; ab=[q for q in pk if abs(q[1])>lim]; print("peaks after",s,": limit %.1f sd, above it %d, on the ligand %d"%(lim,len(ab),sum(lt.query(inb(q[0][None])[0])[0]<1.5 for q in ab)),"| best on the ligand: rank",[(j,round(q[1],1)) for j,q in on[:4]]); out["pk_"+s]=(lim,pk)
        if s!="scale":
            for q in pk[:10]: print("     %+.1f %s %.1f A, HOH %d %.1f A | ligand %.1f A"%(q[1],q[2],q[3],q[5],q[4],lt.query(inb(q[0][None])[0])[0]))
    # occupancy of the authors' pose, displaced waters free
    w=np.array([g["occ"] for g in G]); 
    grp=[[i for i,g in enumerate(G) if g["ch"]==ch_ ] for ch_ in dict.fromkeys(g["ch"] for g in G)]
    for gi in grp:
        w_=w[gi]/w[gi].sum(); cl=sum(k*column(G[i]["el"],G[i]["x"],G[i]["B"]) for k,i in zip(w_,gi)); x=np.concatenate([G[i]["x"] for i in gi]); near=sorted({int(Iw[i]) for q in trw.query_ball_point(inb(x),2.4) for i in q}); cw=[column(["O"],XW[i:i+1],WAT[i][5])*WAT[i][6] for i in near]; X=np.array([cl]+cw).T; print("molecule",G[gi[0]]["ch"],"poses",len(gi),"occupancy in the file, sum %.2f; waters in the way %s"%(w[gi].sum(),[WAT[i][1] for i in near]))
        for s in STG:
            W=WTS[s]; I=np.linalg.inv((X*W[:,None]).T@X); f=I@(X.T@(W*R[s])); f34=I@(X.T@(W[:,None]*R34[s])); q0=(cl@(W*R[s]))/(cl@(W*cl)); q034=(cl@(W[:,None]*R34[s]))/(cl@(W*cl)); m=gm(R[s]); lm=gm(cl); k=map_coordinates(lm,(((x@FRC.T)%1)*np.array(lm.shape)).T,order=1,mode="grid-wrap")
            gr=x[:,None]+np.array([[i,j,l] for i in (-1,-.5,0,.5,1) for j in (-1,-.5,0,.5,1) for l in (-1,-.5,0,.5,1)])[None]; gr=gr.reshape(-1,3); va,vb=at(m,gr),at(lm,gr); print("   %-9s occupancy %.3f | DMSO crystals mean %.3f sd %.3f largest %.3f | %.0f sd | ligand alone %.3f (sd %.3f) | waters %s | map at the atoms %.1f sd, r with the ligand density %.2f"%(s,f[0],f34[0][K32].mean(),f34[0][K32].std(),f34[0][K32].max(),(f[0]-f34[0][K32].mean())/f34[0][K32].std(),q0,q034[K32].std(),f[1:].round(2).tolist(),at(m,x).mean()/m.std(),np.corrcoef(va,vb)[0,1])); out[(G[gi[0]]["ch"],s)]=(f[0],f34[0],q0,at(m,x).mean()/m.std(),np.corrcoef(va,vb)[0,1])
        s="movement"; W=WTS[s]; mm=np.mean(x,0); gain=lambda cc:(lambda g:g*abs(g)/(cc@(W*cc)))(cc@(W*R[s])); g0=gain(cl); al=[]
        for _ in range(60): r_=Rotation.random(random_state=rg.integers(1<<30)).as_matrix(); al.append(gain(sum(k*column(G[i]["el"],(G[i]["x"]-mm)@r_.T+mm,G[i]["B"]) for k,i in zip(w_,gi))))
        print("   turned at random about its centre, 60 times: better than the authors' pose %d; gain %.0f against at most %.0f"%(sum(np.array(al)>=g0),g0,max(al)))
        # what is left once the ligand is in
        f=np.linalg.solve((X*W[:,None]).T@X,X.T@(W*R[s])); rr=R[s]-X@f; lim,pk=peaks(rr,rg); out["left"]=rr; print("   ligand and waters taken out: limit %.1f, peaks above %d, share of the map's power removed %.2f; within 8 A of the ligand"%(lim,sum(abs(q[1])>lim for q in pk),1-(W*rr**2).sum()/(W*R[s]**2).sum())); [print("       %+.1f %s %.1f A, HOH %d %.1f A | ligand %.1f A"%(q[1],q[2],q[3],q[5],q[4],lt.query(inb(q[0][None])[0])[0])) for q in [q for q in pk if lt.query(inb(q[0][None])[0])[0]<8 and abs(q[1])>lim][:8]]
    out.update(R=R,fits=fits,G=G); pickle.dump(out,open(LO/("res_%s.pkl"%s_),"wb"),protocol=4)
    mt=gemmi.Mtz(with_base=True); mt.spacegroup=SG; mt.set_cell_for_all(CELL); mt.add_dataset("maps"); pd=np.degrees(np.angle(ph)); cl_=[H.astype(np.float32)]
    for nme,v in (("SCALE",R["scale"]),("MOVE",R["movement"]),("DENS",R["density"]),("LEFT",out["left"])): mt.add_column("F"+nme,"F"); mt.add_column("P"+nme,"P"); y=v*fs*np.where(cen,1.,2.); cl_.append(np.c_[abs(y),np.where(y<0,(pd+180)%360,pd%360)].astype(np.float32))
    mt.set_data(np.concatenate(cl_,1)); mt.write_to_file(str(LO/("mac1_P%s_maps.mtz"%s_)))
if __name__=="__main__":
    rg=np.random.default_rng(0)
    for a in sys.argv[1:]:
        t0=time.time()
        try: run("UCSF-P"+a,rg); print("%.0fs"%(time.time()-t0),flush=True)
        except Exception: import traceback; print("FAILED",a,traceback.format_exc()[-1500:],flush=True)
    print("DONE")
