"""Rows of the spectral area in the model with the complete catalogue of a case; graphs of simplex/g_7.txt.
usage: xyz_area.py CASE first last"""
import sys, time, numpy as np
from collections import defaultdict, Counter
import witness, t_rows, t_area, formal
from witness import World
import joint_five
case, lo, hi = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); PATH = sys.argv[4] if len(sys.argv) > 4 else "../simplex/g_7.txt"
full = joint_five.records(case)
def build(world, incidence=True):
    import unequal, joint_density, joint_spectral, joint_incidence
    tab = world.table()
    assert {(sz, dest, e, c) for (sz, dest, e, c) in tab} <= full, "profile outside the catalogue"
    s = unequal.build(world.sizes, full, twice=True, star=True)
    for k in ("eq", "pos", "blocks"): setattr(s, k, witness.TL(getattr(s, k)))
    for v in s.views.values(): v.eq, v.pos, v.blocks = s.eq, s.pos, s.blocks
    joint_density.apply(s); joint_spectral.apply(s); joint_spectral.rank_cut(s); joint_spectral.frame_cut(s)
    joint_incidence.apply(s); joint_spectral.pair_charge(s)
    return s, tab
t_area.build = build
total = defaultdict(lambda: [0, 0, 0.0]); bad = Counter()
for k, line in enumerate(open(PATH)):
    if not lo <= k < hi: continue
    N = np.zeros((31, 31), int)
    for t in line.split():
        i, j = map(int, t.split("-")); N[i, j] = N[j, i] = 1
    rng = np.random.default_rng(100+k); G = None
    for _ in range(50):
        G = formal.values(N, rng)
        if G is not None: break
    if G is None: print("graph", k, "no data"); continue
    print("==== graph", k, "state defect", formal.check(N, G), flush=True)
    T = t_area.main(World((10, 10, 11), N, G))
    for q, v in T.stat.items():
        a = total[q]; a[0] += v[0]; a[1] += v[1]; a[2] = max(a[2], v[2])
    for q, v in T.bad.items(): bad[q] += len(v)
print("TOTAL", case, "bad", dict(bad))
for q in sorted(total, key=lambda z: (z.split(":")[0], int(z.split(":")[1]))): print(q, *total[q][:2], f"{total[q][2]:.1e}")
