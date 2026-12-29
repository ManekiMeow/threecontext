from sdp_multi import solve
import itertools, numpy as np
print("2-stars centre 1 (edges 0-1,1-2) all orientations")
for o in itertools.product((0, 1), repeat=2):
    miss = [((0, "Y", 1) if o[0] == 0 else (1, "Y", 0)), ((1, "Y", 2) if o[1] == 0 else (2, "Y", 1))]
    st, v, c = solve(3, miss); print(o, "%.4f" % (3-9*v), np.round([1-9*x for x in c], 3))
print("P4 0-1-2-3 all orientations")
for o in itertools.product((0, 1), repeat=3):
    e = [(0, 1), (1, 2), (2, 3)]
    miss = [((i, "Y", j) if b == 0 else (j, "Y", i)) for (i, j), b in zip(e, o)]
    st, v, c = solve(4, miss); print(o, "%.4f" % (4-9*v), np.round([1-9*x for x in c], 3), flush=True)
