"""Projection onto chemically acceptable geometry, nearest to a given configuration.

The data step moves atoms freely inside a trust region; this puts them back on the set where the
geometry is acceptable, moving them as little as possible.  Minimised is

    || x - y ||^2  +  lam * E(x)

with lam raised until the largest bond and angle deviations fall inside tolerance, so the tolerance
is the stated quantity and lam is an internal device rather than a weight on the result.  Steps come
from the geometry module's own sparse factorisation of 2 J^T W J + diag(extra) + mu I, with the
identity of the distance term supplied as the extra diagonal.
"""
import sys; sys.path.insert(0,".")
import numpy as np, torch
from geom import tables, BOND_SIG, ANGLE_SIG
from phridge.worker.geometry.curvature import RestraintCurvature, GaussNewtonPreconditioner

TOL_BOND=0.02      # A, the largest bond deviation we accept
ALLOW=0.001        # share of bonds and angles exempt from the maximum, so one bad atom cannot govern
TOL_ANGLE=3.0      # degrees

def deviations(cur,x):
    """largest bond and angle deviation, in A and degrees"""
    t=cur.t; xt=torch.as_tensor(x,dtype=torch.float64)
    P=xt[t.bond_i]; d=torch.linalg.norm(P[:,0]-P[:,1],dim=1)
    eb=(d-t.bond_d0).abs(); db=float(torch.quantile(eb,1.0-ALLOW))
    Q=xt[t.angle_i]; u=Q[:,0]-Q[:,1]; v=Q[:,2]-Q[:,1]
    cos=(u*v).sum(1)/(torch.linalg.norm(u,dim=1)*torch.linalg.norm(v,dim=1))
    a=torch.rad2deg(torch.arccos(cos.clamp(-1,1)))
    ea=(a-t.angle_d0).abs(); da=float(torch.quantile(ea,1.0-ALLOW))
    rb=float((eb**2).mean().sqrt()); ra=float((ea**2).mean().sqrt())
    return db,da,rb,ra

def energy_grad(cur,x):
    xt=torch.tensor(np.asarray(x,float),dtype=torch.float64,requires_grad=True)
    E=cur.energy_from_residuals(xt); E.backward()
    return float(E), xt.grad.detach().numpy()

def project(y,cur=None,lam0=1e-3,inner=12,outer=14,verbose=False):
    """nearest configuration to y whose geometry is inside tolerance"""
    if cur is None: cur=RestraintCurvature(tables()[0])
    y=np.asarray(y,float); x=y.copy(); lam=lam0; hist=[]
    for o in range(outer):
        for _ in range(inner):
            E,gE=energy_grad(cur,x)
            g=2.0*(x-y)+lam*gE
            M=GaussNewtonPreconditioner(cur,torch.as_tensor(x,dtype=torch.float64),
                                        extra_diag=np.full(x.size,2.0),damping=1e-6,weight=lam)
            x=x-M.solve(g.ravel()).reshape(x.shape)
        db,da,rb,ra=deviations(cur,x); mv=float(np.sqrt(((x-y)**2).sum(1)).mean())
        hist.append(dict(lam=lam,max_bond=db,max_angle=da,rms_bond=rb,rms_angle=ra,moved=mv))
        if verbose: print("   lam %9.3g  max bond %.4f A (rms %.4f)  max angle %.2f deg (rms %.2f)  moved %.4f A"%(lam,db,rb,da,ra,mv),flush=True)
        if db<=TOL_BOND and da<=TOL_ANGLE: break
        lam*=4.0
    return x,hist
