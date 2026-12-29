#!/bin/sh
# all planted graphs through witness.py, one process at a time (about 20 minutes)
export OMP_NUM_THREADS=1; cd /tmp/claude-0/s/787916103361/scratchpad/review/types
for a in 0 20 40 60 80 100 120 140 160 180 200; do python3 witness.py $(for k in $(seq $a $((a+19))); do [ $k -lt 213 ] && echo p:planted.txt:$k; done) > w_planted_$a.log 2>&1; done
