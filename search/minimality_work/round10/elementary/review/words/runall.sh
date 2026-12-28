#!/bin/bash
# all graphs of pool.pkl in chunks shorter than 110 seconds, then stored graphs and graphs of the bench generator
cd /tmp/claude-0/s/787916103361/scratchpad/review/words; export OMP_NUM_THREADS=1
k=0; while [ $k -lt 294 ]; do timeout 125 python3 check.py 95 $k pool > pool_$k.log 2>&1 || { echo "failed at $k"; tail -3 pool_$k.log; exit 1; }; k=$(head -1 pool_$k.log | awk '{print $4+1}'); done; echo pool done
timeout 125 python3 check.py 60 0 stored > stored.log 2>&1; timeout 125 python3 check.py 60 40 stored2 > stored2.log 2>&1; timeout 125 python3 check.py 90 0 squares > squares.log 2>&1; echo done
