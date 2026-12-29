"""A null for the three-group split: random splits of the same three sizes, scored the same way."""
import sys; sys.path.insert(0,".")
import mixcv; from mixcv import *
if __name__=="__main__":
    t0=time.time(); base,_,_=cv("one cluster",np.zeros(62,int),1)
    lb3=np.array([{"native":0,"ligand":1,"soaked":2}[g] for g in GRP]); t3,pk3,_=cv("native, ligand, soaked",lb3,3)
    print("  assignment: by group",{g:round(float((pk3[lb3==g]==g).mean()),2) for g in range(3)},"| calling everything the biggest group would give %.2f"%(34/62))
    rg=np.random.default_rng(21); r=[]
    for i in range(8):
        p=rg.permutation(62); lb=np.zeros(62,int); lb[p[34:42]]=1; lb[p[42:]]=2; r.append(cv("random 34/8/20",lb,3)[0])
    print("\nthree groups of the same sizes, at random: %.4f to %.4f (median %.4f) | the real groups %.4f | one cluster %.4f"%(min(r),max(r),float(np.median(r)),t3,base))
    print("rank of the real split among the random ones: %d of %d"%(sum(x>=t3 for x in r)+1,len(r)+1))
    print("DONE %.0fs"%(time.time()-t0))
