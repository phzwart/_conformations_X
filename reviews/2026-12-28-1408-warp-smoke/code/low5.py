import sys; sys.path.insert(0,".")
import low1; from low1 import *
S,_=pickle.load(open(LO/"stein.pkl","rb")); mt=gemmi.Mtz(with_base=True); mt.spacegroup=SG; mt.set_cell_for_all(CELL); mt.add_dataset("maps"); pd=np.degrees(np.angle(ph)); c=[H.astype(np.float32)]
for h in ["1908","2385","1864","2074","1913","0604","1936","0577"]: y=S[h]["movement"]*fs; mt.add_column("FP"+h,"F"); mt.add_column("PHP"+h,"P"); c.append(np.c_[abs(y),np.where(y<0,(pd+180)%360,pd%360)].astype(np.float32))
mt.set_data(np.concatenate(c,1)); mt.write_to_file("mac1_low_occupancy_stein.mtz"); print("ok",mt.nreflections)
r=pickle.load(open(LO/"stein_res.pkl","rb"))
for h in ["1908","2385","1864","2074","1913","0604","1936","0577"]: print(h,"map size, movement over scale %.2f, density over scale %.2f"%(r[("rms","movement")][h]/r[("rms","scale")][h],r[("rms","density")][h]/r[("rms","scale")][h]))
