"""All equations of the area on formal configurations; all pair Grams and accessors against direct averages."""
import json, sys, time, pickle
from collections import Counter, defaultdict
import numpy as np
import rec, joint_five
from joint_catalog import records
from prof import CON
from engine import Conf
from values import Direct, ev, mag
import joint_spectral, joint_covariance, joint_density

case, gfile, first, last = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
rec.unequal.Bank.dedup = rec.dedup
t0 = time.time()
s = joint_five.base(case)
print("built", round(time.time()-t0, 1), len(s.ids), flush=True)
recs = joint_five.records(case)
mine = set()
for line in open("../sites_base.txt"):
    if line.startswith("source"): continue
    mine.add(line.split("|")[0].strip().split("/")[-1].split(":")[0])
rows = [r for r in s.eq if rec.source(r)[0] in mine]
names = {i: n for n, i in s.ids.items()}
need = sorted({i for r in rows for i in r})
print("equations", len(rows), "coordinates in them", len(need), flush=True)
graphs = json.load(open(gfile))
stat = defaultdict(lambda: [0, 0, 0.0])
for g in range(first, last):
    nb = graphs[g]
    d = Direct(Conf(nb, CON, seed=g))
    if not d.T.pairs.keys() <= recs:
        print(g, "skip"); continue
    t1 = time.time()
    x = np.full(len(s.ids), np.nan)
    for i in need: x[i] = d.value(names[i])
    x[0] = 1.0
    assert not np.isnan(x[need]).any(), [names[i] for i in need if np.isnan(x[i])][:5]
    worst = 0
    for r in rows:
        v, m = ev(r, x), mag(r, x)
        src = rec.source(r)
        st = stat[src[0], src[1]]
        st[0] += 1
        if m > 1e-9:
            st[1] += 1
            st[2] = max(st[2], abs(v)/m)
            if abs(v)/m > 1e-9:
                print("FAIL", src[:4], v, m)
    print(g, "coordinates", round(time.time()-t1, 1), flush=True)
for k, v in sorted(stat.items()): print(k, "rows", v[0], "nonzero", v[1], "max rel", f"{v[2]:.1e}")
