import sys; sys.path.insert(0,".")
import gemmi,numpy as np,rotlib
from rotlib import LIB,distal,candidates,chis
st=gemmi.read_structure("data/UCSF-P0110/UCSF-P0110_phenix_refined_dimple-input.pdb")
st.remove_alternative_conformations(); st.remove_hydrogens()
print("library types %d, named rotamers %d"%(len(LIB),sum(len(v["rot"]) for v in LIB.values())))
print("\n%-10s %-6s %-26s %-7s %s"%("residue","type","chi1 moves (from bonding)","current","candidate states kept"))
n=0; tot=0; seen={}
for ch in st[0]:
    for r in ch:
        if r.name not in LIB: continue
        d={a.name:(a.element.name,np.array(a.pos.tolist()),a.b_iso) for a in r}
        if not all(x in d for x in LIB[r.name]["axes"][0]): continue
        n+=1; cand=candidates(r.name,d); tot+=len(cand); seen[r.name]=seen.get(r.name,0)+len(cand)
        if n<=8 or (ch.name=="A" and r.seqid.num in (105,148)):
            mv=distal(d,LIB[r.name]["axes"][0])
            print("%-10s %-6s %-26s %-7s %s"%(ch.name+str(r.seqid.num),r.name,",".join(mv),
                  ",".join("%.0f"%c for c in chis(r.name,d)),
                  ", ".join("%s(%.0f%%)"%(a,f) for a,_,f in cand[:5])+(" ..." if len(cand)>5 else "")))
print("\nresidues with a rotatable side chain: %d"%n)
print("candidate alternate states over all of them: %d, mean %.1f per residue"%(tot,tot/n))
print("by type, most candidates first:",sorted(seen.items(),key=lambda t:-t[1])[:6])
