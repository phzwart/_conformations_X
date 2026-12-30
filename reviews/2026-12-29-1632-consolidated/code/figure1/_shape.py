
import sys; sys.path.insert(0,".")
import numpy as np, rot4
from rot4 import *
def report(X,Z,nm,base=0.0):
    I,s2,phi=I_of(rotate(X,base),Z,6.0,B0,phase=True)
    d=dists(X)
    print("\n== %s =="%nm)
    print("   coords:",np.round(X,3).tolist())
    print("   Z:",Z.tolist())
    print("   six distances: %s"%np.round(np.sort(d),3).tolist())
    print("   distinct to 0.01 A: %s"%(len(set(np.round(d,2)))==6))
    print("   min model I / mean I : %.3e   (min %.3e, mean %.3e)"%(I.min()/I.mean(),I.min(),I.mean()))
    print("   reflections with I < 1e-6 of mean: %d of %d"%(int((I<1e-6*I.mean()).sum()),len(I)))
    near=np.minimum(np.abs(np.mod(phi,np.pi)),np.abs(np.pi-np.mod(phi,np.pi)))
    print("   phases: %d of %d within 0.05 rad of 0 or pi (centrosymmetric would be all)"%(int((near<0.05).sum()),len(phi)))
    print("   phase spread: sd %.3f rad"%float(np.std(np.mod(phi+np.pi,2*np.pi)-np.pi))
          )
    return I
report(SQ,Z_SQ,"the square, as used so far")
report(SQ,Z_SQ,"the square, mean orientation turned 14.3 deg",base=0.25)
X,Z=scalene(); report(X,Z,"scalene quadrilateral, 3 C + 1 S")
b=alt_site(X,j=3)
print("\n== proposed alternate site for the S atom (atom 4) ==")
print("   S at %s -> alternate at %s"%(np.round(X[3],3).tolist(),np.round(b[1],3).tolist()))
print("   distance moved %.2f A ; clearance from every other atom %.2f A"%(b[2],b[0]))
print("   distances from alternate to the three C: %s"%np.round(np.linalg.norm(X[:3]-b[1],axis=1),2).tolist())
