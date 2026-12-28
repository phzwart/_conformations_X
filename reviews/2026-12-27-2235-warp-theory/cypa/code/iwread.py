import pickle,numpy as np,os,glob
P="iser/win_%s_%s_%d.pkl"; pl=pickle.load(open("iser/plant11_Z.pkl","rb")); pk=[int(x) for x in pl["pick"]]; occ=pl["occ"]; occ=(occ-occ.mean())/np.linalg.norm(occ-occ.mean())
def stitch(o,h):
    n=len(o); Mb=[];z=[]
    for i in range(n):
        ws=[o[k] for k in range(max(0,i-h),min(n,i+h+1))]; Mb.append(np.mean([w["M"]/w["sd"] for w in ws],0)); z.append(np.mean([np.trace(w["M"])/w["sd"] for w in ws]))
    return np.array(Mb),np.array(z)
def kappa(Mb): f=Mb.reshape(len(Mb),-1); f=f/np.linalg.norm(f,axis=1,keepdims=True); return f@f.T
def lead(M): l,V=np.linalg.eigh(M); return l[-1]/abs(l).sum(),V[:,-1]
if __name__=="__main__":
  for g in("free","gp"):
    for h in(1,3):
        dec=[]; K=[]
        for s in range(1,9):
            if os.path.exists(P%(g,"fr",s)):
                byr,o=pickle.load(open(P%(g,"fr",s),"rb")); 
                if h in o: Mb,z=stitch(o[h],h); dec.append(z); K.append(kappa(Mb))
        if dec: d=np.array(dec); line=d.max(1); far=np.concatenate([k[np.triu_indices(len(k),2*h+2)] for k in K]); print(g,"h",h,"moved chains",len(dec),"score median %.2f sd %.2f, largest per chain"%(np.median(d),d.std()),line.round(1).tolist(),"| similarity of far pairs: median %.2f, 95%% %.2f, 99%% %.2f"%(np.median(far),*np.percentile(far,[95,99])))
        for lab in("fr","plant11","plant22"):
            if not os.path.exists(P%(g,lab,0)): continue
            byr,o=pickle.load(open(P%(g,lab,0),"rb")); Mb,z=stitch(o[h],h); k=kappa(Mb); far=k[np.triu_indices(len(k),2*h+2)]; t=np.argsort(-z)[:12]; L=line.max() if dec else 99
            print("  ",lab,"h",h,"median %.2f max %.2f over line(%.1f): %d"%(np.median(z),z.max(),L,(z>L).sum()),[(byr[i],round(float(z[i]),1)) for i in t],"far similarity median %.2f 95%% %.2f"%(np.median(far),np.percentile(far,95)))
            if lab!="fr": ii=[byr.index(x) for x in pk]; print("      planted:",[(byr[i],round(float(z[i]),1),round(float(abs(lead(Mb[i])[1]@occ)),2)) for i in ii],"found",sum(z[i]>L for i in ii))
            else: print("      pattern of top",[(byr[i],round(float(lead(Mb[i])[0]),2),lead(Mb[i])[1].round(1).tolist()) for i in t[:6]]); print("      Fraser",[(r,round(float(z[byr.index(r)]),1)) for r in(55,61,98,99,113)], "90:",round(float(z[byr.index(90)]),1))
