#!/bin/bash
# all direct comparisons, one after the other (one thread, about ten minutes on a free core), then the table
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1 LIMIT=3000
python3 witness.py own graphs_walk_1.pkl > witness_own1.log 2>&1
python3 witness.py own graphs_walk_2.pkl 100 > witness_own2.log 2>&1
python3 witness.py own graphs_walk_3.pkl 200 > witness_own3.log 2>&1
python3 witness.py own graphs_walk_4.pkl 300 > witness_own4.log 2>&1
python3 witness.py leaf 1 2 3 5 9 10 14 > witness_leaf.log 2>&1
python3 witness.py random 0 2 4 6 8 > witness_random.log 2>&1
python3 witness.py stored 0 15 > witness_stored.log 2>&1
python3 table.py > table.log 2>&1
