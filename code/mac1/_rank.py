import sys, os, time
sys.path.insert(0,".")
import bf
print("worker KW=%d KB=%d" % (bf.KW, bf.KB), flush=True)
for k in range(6):
    t0 = time.time(); bf.run4((0, k))
    print("  k%d%d fold %d done %.0fs" % (bf.KW, bf.KB, k, time.time()-t0), flush=True)
print("worker KW=%d KB=%d finished" % (bf.KW, bf.KB), flush=True)
