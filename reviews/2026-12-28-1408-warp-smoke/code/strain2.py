
import sys; sys.path.insert(0,".")
import mix; from mix import *
"""Independent of our fit: do the authors' own per-crystal models get longer along c when the cell gets shorter?"""
cells=[];ext=[];rg_=[]
for d in IDS_MIX:
    st=gemmi.read_structure(str(mac.DATA/d/(d+"_dimple_refined.pdb"))); m=st[0]
    x=np.array([list(a.pos.tolist()) for ch in m for r in ch if r.name!="HOH" for a in r if a.element.name!="H"])
    f=np.array(st.cell.frac.mat.tolist()); cells.append([st.cell.a,st.cell.c])
    c=x-x.mean(0); ext.append([np.sqrt((c[:,0]**2+c[:,1]**2).mean()),np.sqrt((c[:,2]**2).mean())])
cells=np.array(cells); ext=np.array(ext); ea=cells[:,0]/cells[:,0].mean()-1; ec=cells[:,1]/cells[:,1].mean()-1
sa=ext[:,0]/ext[:,0].mean()-1; sc=ext[:,1]/ext[:,1].mean()-1
print("the authors' own refined models, 62 crystals, no fit of ours involved")
print("  spread of the contents along c against cell c: slope %+.2f, r %+.2f"%(np.polyfit(ec,sc,1)[0],np.corrcoef(ec,sc)[0,1]))
print("  spread across a,b against cell a:            slope %+.2f, r %+.2f"%(np.polyfit(ea,sa,1)[0],np.corrcoef(ea,sa)[0,1]))
print("  spread along c against cell a: slope %+.2f | spread across a,b against cell c: slope %+.2f"%(np.polyfit(ea,sc,1)[0],np.polyfit(ec,sa,1)[0]))
print("  cell c %.2f to %.2f A, spread of the contents along c %.3f to %.3f A"%(cells[:,1].min(),cells[:,1].max(),ext[:,1].min(),ext[:,1].max()))
# per molecule, so a change in how the two molecules sit apart does not masquerade as molecular strain
pm=[]
for d in IDS_MIX:
    st=gemmi.read_structure(str(mac.DATA/d/(d+"_dimple_refined.pdb"))); m=st[0]; o=[]
    for ch in m:
        x=np.array([list(a.pos.tolist()) for r in ch if r.name!="HOH" for a in r if a.element.name!="H"])
        if len(x)>500: c=x-x.mean(0); o.append(np.sqrt((c[:,2]**2).mean()))
    pm.append(np.mean(o))
pm=np.array(pm); s1=pm/pm.mean()-1
print("  one molecule alone, spread along c against cell c: slope %+.2f, r %+.2f"%(np.polyfit(ec,s1,1)[0],np.corrcoef(ec,s1)[0,1]))
print("  so the two molecules moving apart accounts for %.2f of the apparent whole-cell effect"%(1-np.polyfit(ec,s1,1)[0]/np.polyfit(ec,sc,1)[0]))
