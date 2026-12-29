import sys; sys.path.insert(0,".")
import low1; from low1 import *
import io,zipfile,urllib.request
from scipy.ndimage import gaussian_filter
from scipy.stats import f as Fd, spearmanr
HITS=["1908","2385","0604","2074","1864","1913","1936","0577"]; B=base(); O=pickle.load(open(LO/"nohit.pkl","rb")); sel=[d for d in json.load(open(LO/"nohit.json")) if d in O]; S0,_=pickle.load(open(LO/"stein.pkl","rb")); f_=np.where(cen,1.,.5); nm=[i[-4:] for i in IDS[:34]]; tab={d["A"]:d for d in json.load(open("gahbauer_tables.json"))["3. X-ray_all_datasets"][2:] if d.get("A")}
S={x:{k:v*f_ for k,v in q.items()} for x,q in S0.items()}; S.update({d[-4:]:{k:v*f_ for k,v in O[d]["S"].items()} for d in sel}); NEW=[d[-4:] for d in sel]; tr32=[x for x in nm if x not in ("0102","0113")]
# ---- 1. place in the manifold
def vec(c,a): return np.r_[c[24:27],c[28:31],a]
def maha(v,T,ix): T=T[:,ix]; C=np.cov(T.T); return float((v[ix]-T.mean(0))@np.linalg.solve(C,v[ix]-T.mean(0)))
IX={"warp and B":np.arange(6),"density":np.arange(6,9),"all nine":np.arange(9)}; V32=np.array([vec(B["CO"][n][0],B["CD"][n][1]) for n in K32]); hold={k:[] for k in IX}; hs=[]; hid=[]; rs32=np.array([B["CO"][n][0][:24] for n in K32])
for k,(te,tr,r) in O["folds"].items():
    T=np.array([vec(r[n][0],r[n][1]) for n in tr]); G=np.array([r[n][0][:24] for n in tr])
    for n in te:
        for a,ix in IX.items(): hold[a].append(maha(vec(r[n][0],r[n][1]),T,ix)*(len(tr)-len(ix))*len(tr)/len(ix)/(len(tr)**2-1))
        hs.append(np.sqrt((((r[n][0][:24]-G.mean(0))/G.std(0,ddof=1))**2).mean())); hid.append(n)
Fv={}
Rs={h:pickle.load(open(LO/("res_%s.pkl"%h),"rb")) for h in HITS}
def add(x,c,a): v=vec(c,a); Fv[x]={k:maha(v,V32,ix)*(32-len(ix))*32/len(ix)/(32**2-1) for k,ix in IX.items()}; Fv[x]["pose"]=float(np.sqrt((((c[:24]-rs32.mean(0))/rs32.std(0,ddof=1))**2).mean())); Fv[x]["z"]=((v-V32.mean(0))/V32.std(0,ddof=1)).round(1).tolist()
for n in TWO: add(nm[n],B["CO"][n][0],B["CD"][n][1])
for h in HITS: add(h,Rs[h]["fits"]["movement"][0],Rs[h]["fits"]["density"][1])
for d in sel: add(d[-4:],O[d]["fits"]["movement"][0],O[d]["fits"]["density"][1])
print("distance from the series, F ratio (1 = typical member). DMSO crystals placed in a series that never saw them:"); 
for a in IX: h=np.array(hold[a]); print("  %-10s median %.2f, 90%% %.2f, largest %.2f (P%s); limit of the F test at 1%% %.2f"%(a,np.median(h),np.quantile(h,.9),h.max(),nm[hid[int(h.argmax())]],Fd.ppf(.99,len(IX[a]),32-len(IX[a]))))
print("  rigid and stretch, rms in spreads: held-out median %.2f largest %.2f"%(np.median(hs),max(hs))); lim={a:max(hold[a]) for a in IX}
c32=np.array([float(tab[i]["Y"]) for i in [IDS[n] for n in K32]]); a32=np.array([float(tab[IDS[n]]["W"]) for n in K32]); print("cell of the 32: a %.2f to %.2f, c %.2f to %.2f"%(a32.min(),a32.max(),c32.min(),c32.max()))
# ---- 2. maps and base level
res={}
for s in ("movement","density"):
    mp={x:gm(S[x][s],2.5).astype(np.float32) for x in S}; SH=mp["0067"].shape; G_=np.stack(np.meshgrid(*[np.arange(a)/a for a in SH],indexing="ij"),-1).reshape(-1,3)@ORT.T; dp,ip=trp.query(G_); dp=dp.reshape(SH); free=dp>1.8; vox=np.array([CELL.a,CELL.b,CELL.c])/SH; rm={x:float(m.std()) for x,m in mp.items()}; r32=np.median([rm[x] for x in tr32]); sm={x:gaussian_filter(m,1./vox,mode="wrap")/rm[x] for x,m in mp.items()}; A=np.array([sm[x] for x in nm]); mu,sd=A.mean(0),A.std(0,ddof=1); fl=np.median(sd[free])*.7; nul=[]
    for i in range(34): k=np.arange(34)!=i; z=(A[i]-A[k].mean(0))/np.maximum(A[k].std(0,ddof=1),fl); nul.append((float(z[free].max()),float((-z)[free].max()),float(z.max())))
    nul=np.array(nul); L_=nul[:,0].max(); print("\n== after",s,": strongest feature of a DMSO crystal, median %.1f largest %.1f; negative largest %.1f"%(np.median(nul[:,0]),L_,nul[:,1].max())); feats=[]
    for x in NEW+HITS:
        z=np.where(free,(sm[x]-mu)/np.maximum(sd,fl),-99); neg=float(np.where(free,-(sm[x]-mu)/np.maximum(sd,fl),-99).max()); zz=z.copy(); o=[]
        for _ in range(8):
            i=np.unravel_index(zz.argmax(),SH)
            if zz[i]<min(L_,6): break
            p=(np.array(i)/np.array(SH))@ORT.T; j=Ic[trp.query(p)[1]]; o.append((round(float(zz[i]),1),"%s%d %s"%(AT[j][0],AT[j][1],AT[j][2]),p,float(mp[x][i]))); near=cKDTree(copies(p[None])[0]).query(G_)[0].reshape(SH)<3; zz[near]=-99
        top=float(z.max()); res[(s,x)]=(top,neg,rm[x]/r32,o); feats+=[(x,)+q for q in o if q[0]>L_]
        if s=="movement":
            q=Fv[x]; t=tab["UCSF-P"+x]; print("P%s %s %s c %.2f a %.2f mos %.2f | manifold F: warp+B %.1f%s density %.1f%s all %.1f%s; pose %.1f | unexplained %.2f of a DMSO map | strongest %.1f%s, negative %.1f | %s"%(x,"LIGAND" if x in HITS else "      ",t["J"][:4],float(t["Y"]),float(t["W"]),float(t["V"]),*sum([[q[a],"*" if q[a]>lim[a] else ""] for a in IX],[]),q["pose"],rm[x]/r32,top,"*" if top>L_ else "",neg,[(q_[0],q_[1]) for q_ in o if q_[0]>L_][:5])); print("        numbers in spreads",q["z"])
        else: print("P%s unexplained %.2f, strongest %.1f%s, %s"%(x,rm[x]/r32,top,"*" if top>L_ else "",[(q_[0],q_[1]) for q_ in o if q_[0]>L_][:4]))
    # places that recur
    used=[0]*len(feats); print(" places above the limit that recur (within 2.5 A, copies included):")
    for i,q in enumerate(feats):
        if used[i]: continue
        T_=cKDTree(copies(q[3][None])[0]); g=[j for j in range(len(feats)) if T_.query(inb(feats[j][3][None])[0])[0]<2.5]
        for j in g: used[j]=1
        if len({feats[j][0] for j in g})>1: print("   %s: %s"%(q[2],sorted({(feats[j][0],feats[j][1]) for j in g},key=lambda t:-t[1])))
    res[(s,"feats")]=feats; res[(s,"null")]=nul
    if s=="movement":
        # crystals whose compound bound in another crystal
        zf=zipfile.ZipFile(io.BytesIO(urllib.request.urlopen("https://zenodo.org/records/6974665/files/mac1_ligand-bound_states.zip?download=1",timeout=600).read())); lt=[d for d in json.load(open("gahbauer_tables.json"))["4. ligand_summary"][2:] if d.get("AC")]
        for x in NEW:
            for d in lt:
                if d["B"]!=tab["UCSF-P"+x]["B"]: continue
                n=[q for q in zf.namelist() if q.endswith(d["AC"]+"_ligand-bound_state.pdb") and not q.startswith("__")][0]; p=LO/("pose_"+d["AC"]); p.mkdir(exist_ok=True); (p/"ligand.pdb").write_bytes(zf.read(n))
                for g in ligand("pose_"+d["AC"]):
                    full=at(gm(column(g["el"],g["x"],g["B"]),2.5),g["x"]).mean(); v={y:at(mp[y],g["x"]).mean() for y in mp}; dm=np.array([v[y] for y in nm]); oc=lambda y:v[y]/full; print("   same compound %s bound in P%s (%s, molecule %s, 1-BDC %s): density at its atoms in P%s %+.3f e/A3 = occupancy %.3f | DMSO sd %.3f largest %.3f | other PanDDA-negative crystals sd %.3f largest %.3f | in units of the DMSO spread %.1f"%(d["B"],d["A"][-4:],d["AC"],g["ch"],d["I"],x,v[x],oc(x),dm.std()/full,dm.max()/full,np.std([oc(y) for y in NEW if y!=x]),max(oc(y) for y in NEW if y!=x),(v[x]-dm.mean())/dm.std())); res[("same",x,d["AC"],g["ch"])]=(oc(x),dm/full)
pickle.dump(dict(res=res,Fv=Fv,hold=hold,hs=hs,lim=lim,NEW=NEW),open(LO/"nohit_res.pkl","wb"))
x=NEW; print("\nacross the 20: rank r of distance (all nine) with c %.2f, with unexplained %.2f; of strongest feature with distance %.2f"%(spearmanr([Fv[q]["all nine"] for q in x],[float(tab["UCSF-P"+q]["Y"]) for q in x])[0],spearmanr([Fv[q]["all nine"] for q in x],[res[("movement",q)][2] for q in x])[0],spearmanr([Fv[q]["all nine"] for q in x],[res[("movement",q)][0] for q in x])[0])); print("DONE")
