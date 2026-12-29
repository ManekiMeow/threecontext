"""Negative control for bb_tail.py: with a target below a value attained by a true tail (1.0650) the search must NOT close;
with a target above it, it should close (given enough boxes)."""
import bb_tail, sys
for tgt,tm in ((1.05,25),(1.10,45)):
    bb_tail.TARGET=tgt
    print("target %.2f ->"%tgt, bb_tail.run(True,True,tm),flush=True)
