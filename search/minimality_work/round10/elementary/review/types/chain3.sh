#!/bin/sh
cd /tmp/claude-0/s/787916103361/scratchpad/review/types
while pgrep -f chain2.sh >/dev/null; do sleep 3; done
timeout 400 ./walk_noleaf 21 300 > g_noleaf.txt 2> g_noleaf.log
