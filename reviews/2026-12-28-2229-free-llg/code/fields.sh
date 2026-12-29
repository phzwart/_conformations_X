cd /root/claude-science-work/claude-042486f3/.cache/fit32; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
while ! grep -q "SAVED\|Error" s1.log; do sleep 5; done
for t in new old; do
 if [ $t = new ]; then export REFPDB=/root/claude-science-work/claude-042486f3/.cache/fit32/s1.pdb RAND=1; else export REFPDB=/root/claude-science-work/claude-042486f3/.cache/mac1/input_P0110.pdb RAND=0; fi
 export RUNDIR=run_$t; mkdir -p run_$t; /root/.claude-science/cc/042486f3ed904967/compute.envs/gen/c8842782e15371e999421a8df1d08693e6b5f4c5f475ec6ca33aebde29057402/bin/python drive.py > drive_$t.log 2>&1; /root/.claude-science/cc/042486f3ed904967/compute.envs/gen/c8842782e15371e999421a8df1d08693e6b5f4c5f475ec6ca33aebde29057402/bin/python freell.py > freell_$t.log 2>&1
done; echo ALLDONE > fields.done
