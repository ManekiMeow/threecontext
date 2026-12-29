"""Every nonnegative form of the area against the directly computed quantity."""
import json, sys, time
from collections import defaultdict
import numpy as np
import rec, joint_five
from prof import CON
from engine import Conf
from values import Direct, ev, mag
import direct_pos

case, gfile, first, last = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
rec.unequal.Bank.dedup = rec.nodedup
t0 = time.time()
s = joint_five.base(case)
print("built", round(time.time()-t0, 1), len(s.ids), len(s.pos), flush=True)
recs = joint_five.records(case)
mine = set()
for line in open("../sites_base.txt"):
    if line.startswith("source"): continue
    mine.add(line.split("|")[0].strip().split("/")[-1].split(":")[0])
rows = [r for r in s.pos if rec.source(r)[0] in mine]
names = {i: n for n, i in s.ids.items()}
need = sorted({i for r in rows for i in r})
print("forms", len(rows), "coordinates", len(need), flush=True)
graphs = json.load(open(gfile))
stat = defaultdict(lambda: [0, 0, 0.0, 0])
fails = 0
for g in range(first, last):
    d = Direct(Conf(graphs[g], CON, seed=100+g))
    if not d.T.pairs.keys() <= recs:
        print(g, "skip"); continue
    t1 = time.time()
    x = np.full(len(s.ids), np.nan)
    for i in need: x[i] = d.value(names[i])
    x[0] = 1.0
    assert not np.isnan(x[need]).any(), [names[i] for i in need if np.isnan(x[i])][:5]
    for r in rows:
        m = mag(r, x)
        meta = rec.source(r)
        st = stat[meta[0], meta[1]]
        st[0] += 1
        if m < 1e-12 and meta[:2] not in (("joint_middle.py", 42), ("joint_capacity.py", 82)):
            continue
        v = ev(r, x)
        w = direct_pos.want(d, meta)
        if isinstance(w, str) or w is None:
            st[3] += 1
            continue
        if isinstance(w, tuple):
            w = min(w[1], key=lambda y: abs(y-v))
        if m > 1e-12: st[1] += 1
        dev = abs(v-w)/max(m, abs(w), 1e-9)
        st[2] = max(st[2], dev)
        if dev > 1e-9:
            fails += 1
            if fails < 30: print("FAIL", meta[:4], meta[5], v, w, m)
    print(g, round(time.time()-t1, 1), flush=True)
for k, v in sorted(stat.items()): print(k, "rows", v[0], "nonzero", v[1], "max rel", f"{v[2]:.1e}", "no formula", v[3])
