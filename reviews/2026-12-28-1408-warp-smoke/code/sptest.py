import sys; sys.path.insert(0,".")
from sparse import *
rs=[]
for s in range(3):
    a,b,r=adjoint_test(s); rs.append(r); print("seed %d:  r.Aq = %12.5g   ATr.q = %12.5g   ratio %.8f"%(s,a,b,r))
rs=np.array(rs); print("\nratios agree to %.2e of their mean"%(rs.std()/abs(rs.mean())))
print("ADJOINT OK" if rs.std()/abs(rs.mean())<1e-6 else "STILL NOT ADJOINT")
print("constant to fold into the step size: %.8f"%rs.mean())
