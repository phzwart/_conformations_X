import pickle,glob,numpy as np,json,os,sys
sys.path.insert(0,"."); 
class U(pickle.Unpickler):
    def find_class(s,m,n): return type("Box",(),{}) if n=="Box" else super().find_class(m,n)
E={}
for f in sorted(glob.glob("d2.0/folds/f[0-5].pkl")): E.update(U(open(f,"rb")).load()["e"])
n=sorted(E); print(len(n),"crystals")
for a,b in [("A B","A scale"),("A K1","A B"),("A K2","A B"),("A K3","A B"),("A K5","A B"),("M rigid","M placed"),("M stretch","M rigid"),("M modes1","M stretch"),("M modes2","M stretch"),("M modes3","M stretch"),("M modes4","M stretch"),("M modes8","M stretch"),("M random2 0","M stretch"),("M random2 1","M stretch"),("M stretch","A B"),("M modes4","A B"),("M modes4 K1","M modes4"),("M modes4 K3","M modes4"),("M modes4 K5","M modes4"),("M stretch K3","M stretch"),("M modes4 K3","M stretch K3"),("M modes4 K3","A K3"),("M modes4 K3","A B")]:
    d=np.array([E[i][a]-E[i][b] for i in n]); print("%-14s over %-13s mean %.4f median %.4f improved %d of %d"%(a,b,d.mean(),np.median(d),(d>0).sum(),len(d)))
