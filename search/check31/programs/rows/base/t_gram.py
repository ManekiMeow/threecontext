"""Every block of the area against the directly computed Gram matrix, entry by entry."""
import json, sys, time
from collections import defaultdict
import numpy as np
import rec, joint_five
from prof import CON
from engine import Conf
from values import Direct, ev, mag
import direct_gram

case, gfile, first, last = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
rec.unequal.Bank.dedup = rec.nodedup
t0 = time.time()
s = joint_five.base(case)
print("built", round(time.time()-t0, 1), len(s.ids), len(s.blocks), flush=True)
recs = joint_five.records(case)
mine = set()
for line in open("../sites_base.txt"):
    if line.startswith("source"): continue
    mine.add(line.split("|")[0].strip().split("/")[-1].split(":")[0])
rows = [r for r in s.blocks if rec.source(r)[0] in mine]
names = {i: n for n, i in s.ids.items()}
need = sorted({i for r in rows for l in r for e in l for i in e})
print("blocks", len(rows), "coordinates", len(need), flush=True)
graphs = json.load(open(gfile))
stat = defaultdict(lambda: [0, 0, 0, 0, 0.0, 0])
fails = 0
for g in range(first, last):
    d = Direct(Conf(graphs[g], CON, seed=200+g))
    if not d.T.pairs.keys() <= recs:
        print(g, "skip"); continue
    t1 = time.time()
    x = np.full(len(s.ids), np.nan)
    for i in need: x[i] = d.value(names[i])
    x[0] = 1.0
    assert not np.isnan(x[need]).any(), [names[i] for i in need if np.isnan(x[i])][:5]
    for r in rows:
        meta = rec.source(r)
        st = stat[meta[0], meta[1]]
        st[0] += 1
        n = len(r)
        A = np.array([[ev(e, x) for e in l] for l in r])
        B = np.array([[mag(e, x) for e in l] for l in r])
        st[2] = max(st[2], n)
        W = direct_gram.want(d, meta, r)
        if isinstance(W, str) or W is None:
            st[5] += 1
            continue
        if isinstance(W, tuple):
            W = min(W[1], key=lambda y: abs(y-A).max())
        assert W.shape == A.shape, (meta, W.shape, A.shape)
        if B.max() > 1e-12: st[1] += 1
        st[3] += int((B > 1e-12).sum())
        scale = max(B.max(), abs(W).max(), 1e-9)
        dev = abs(A-W).max()/scale
        st[4] = max(st[4], dev)
        if dev > 1e-9:
            fails += 1
            if fails < 20:
                ij = np.unravel_index(abs(A-W).argmax(), A.shape)
                print("FAIL", meta[:4], ij, A[ij], W[ij])
    print(g, round(time.time()-t1, 1), flush=True)
for k, v in sorted(stat.items()):
    print(k, "blocks", v[0], "nonzero", v[1], "max order", v[2], "nonzero entries", v[3], "max rel", f"{v[4]:.1e}", "no formula", v[5])
