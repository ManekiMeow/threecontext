cd /tmp/claude-0/s/787916103361/scratchpad/review/checker; export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1; ulimit -v 2600000
A="coupled.py:apply:132 edge_commutator.py:build:82 edge_commutator.py:build:85 edge_commutator.py:build:140"
timeout 900 python3 official_without.py leaf $A rootwords.py:root:161 > without.log 2>&1
timeout 900 python3 official_without.py leaf $A >> without.log 2>&1
timeout 900 python3 official_without.py noleaf $A rootwords.py:root:161 >> without.log 2>&1
