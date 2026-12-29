"""Evaluate every equation of the model whose coordinates are all known to world.py on a formal example."""
import sys, pickle
from collections import Counter
from world import *
case, gc, gs, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
m = pickle.load(open(f"eq_{case}.pkl", "rb"))
w = formal(load_graphs()[gc, gs], (10, 10, 11), np.random.default_rng(seed))
ids = m["ids"]
val, unk = {}, Counter()
for i, name in enumerate(ids):
    try:
        val[i] = w.value(name)
    except KeyError:
        unk[(name[0] if not isinstance(name[0], tuple) else "view", name[1] if len(name) > 1 and not isinstance(name[1], tuple) else "")] += 1
print("known coordinates", len(val), "of", len(ids), "unknown kinds", dict(unk))
tested = bad = 0
worst = 0
used = Counter()
for r in m["eq"]:
    if all(i in val for i, c in r.items() if c):
        x = sum(c * val[i] for i, c in r.items())
        sc = max(1, sum(abs(c * val[i]) for i, c in r.items()))
        tested += 1
        worst = max(worst, abs(x) / sc)
        if abs(x) > 1e-8 * sc:
            bad += 1
            if bad < 6:
                print("NONZERO", x, sc, [(ids[i], c) for i, c in list(r.items())[:6]])
        for i in r:
            n = ids[i]
            used[(n[0] if not isinstance(n[0], tuple) else "view", n[1] if not isinstance(n[1], tuple) and len(n) > 1 else "", n[2] if n[0] == "spectral" else "")] += 1
print("equations", len(m["eq"]), "tested", tested, "nonzero", bad, "worst rel", worst)
print(dict(used))
