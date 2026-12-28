#!/bin/bash
cd /tmp/claude-0/s/787916103361/scratchpad/review/words; export OMP_NUM_THREADS=1
while pgrep -f runall.sh > /dev/null; do sleep 3; done
timeout 109 python3 pertype.py 95 > pertype_pool.log 2>&1; timeout 109 python3 pertype.py 95 missing > pertype_missing.log 2>&1
for s in 1 20 40; do timeout 109 python3 check.py 80 $s leaf > leaf_$s.log 2>&1; done
timeout 109 python3 check.py 80 60 bench > bench_60.log 2>&1; echo done
