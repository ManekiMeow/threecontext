#!/bin/bash
# successive novelty walks, each starting from the graphs found before
cd /tmp/claude-0/s/787916103361/scratchpad/review/paths
for s in 2 3 4 5 6 7 8 9; do nice -n 10 out/novel out/types.txt out/nov$((s-1)).txt out/nov$s.txt 100 $s; done
