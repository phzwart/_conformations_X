"""Does the projection restore geometry while staying near the configuration it was given?"""
import sys; sys.path.insert(0,".")
import low1; from low1 import *
from geom import tables
from proj import project, deviations, RestraintCurvature
import numpy as np
cur=RestraintCurvature(tables()[0]); rg=np.random.default_rng(0)
for sh in (0.05,0.15,0.30):
    y=X0_+rg.normal(0,sh,X0_.shape)
    db,da,rb,ra=deviations(cur,y)
    print("\nshaken %.2f A rms: max bond %.4f A (rms %.4f), max angle %.2f deg (rms %.2f)"%(sh,db,rb,da,ra),flush=True)
    x,h=project(y,cur,verbose=True)
    d_from_y=float(np.sqrt(((x-y)**2).sum(1)).mean()); d_from_0=float(np.sqrt(((x-X0_)**2).sum(1)).mean())
    y_from_0=float(np.sqrt(((y-X0_)**2).sum(1)).mean())
    print("  result: moved %.4f A from the data step, sits %.4f A from the start (the step was %.4f A out)"%(
        d_from_y,d_from_0,y_from_0),flush=True)
    print("  kept %.0f%% of the displacement"%(100*d_from_0/y_from_0),flush=True)
