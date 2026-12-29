#!/bin/sh
# after run_all.sh: walk without strictness, and a long attempt at the types not met so far (class (1,2) left out)
cd /tmp/claude-0/s/787916103361/scratchpad/review/types
while pgrep -f run_all.sh >/dev/null; do sleep 3; done
timeout 200 ./walk_weak 11 150 > g_weakwalk.txt 2> g_weakwalk.log
timeout 700 ./plant t3.txt 300000 17 600 1 > g3.txt 2> g3.log
