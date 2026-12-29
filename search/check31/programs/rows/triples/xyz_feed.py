"""Model with the complete catalogue of a case for the programs of the triples area: absent classes get the value zero.
usage: xyz_feed.py CASE graphfile(i-j lists) first last"""
import sys, time, traceback, json
from collections import defaultdict, Counter
import numpy as np
import core, feed, rows_a, rows_b, joint_five
from core import Data
case, path, lo, hi = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
full = joint_five.records(case); t0 = time.time()
s, base = feed.model(full)
print("model", len(s.ids), round(time.time()-t0, 1), flush=True)
def kind(n):
    if isinstance(n[0], tuple): return "view", (n[1] if isinstance(n[1], str) else "pair")
    return n[0], (n[1] if isinstance(n[1], str) else "")
def absent(n, facts, classes, meets):
    """True if the name belongs to a pair type, a root class or an edge class which does not occur in the example."""
    if isinstance(n[0], tuple):
        o = n[0]
        if isinstance(n[1], tuple): (col, e, c) = n[1]; return (o, col[1], bool(e), c) not in facts
        if n[1] == "energy": return (o, 1, True, n[2]) not in facts
        if n[1] == "twice": return (o, n[2]) not in classes
        return False
    if n[0] == "joint" and n[1] in ("square", "half_product"): return n[2] not in facts
    if n[0] == "joint" and n[1] == "half_second": return n[2] not in classes
    if n[0] in ("wedge_fourth", "path_edge"): return n[1] not in facts
    if n[0] == "spectral" and n[1] == "pair": return (n[4], n[3], False, n[5]) not in facts
    if n[0] == "spectral" and n[1] == "root": return (n[3], n[4]) not in classes
    if n[0] == "spectral" and n[1] == "word": return (n[2], n[3]) not in classes
    if n[0] in ("inc_A", "inc_nonedge", "rect_mix", "simplex", "simplex_energy"): return (n[1], n[2]) not in classes
    if n[0] == "inc_edge": return (n[1], n[2], n[3]) not in meets
    if n[0] == "wedge_second": return (n[1], n[2], n[3]) not in meets
    if n[0] == "pair_t2": return (n[2], n[1], False, n[3]) not in facts and (n[2], n[1], True, n[3]) not in facts
    if n[0] == "quotient": return any((o, d) not in classes for o, d in OWN(n))
    return False
def OWN(n):
    return []
class Pre(core.Values):
    def __init__(self, D, s):
        super().__init__(D, s)
        facts = PRE["facts"]
        classes = {(o, D.deg(i, q[1], q[2])) for o, qs in D.orders.items() for q in qs for i in D.ctx[q[0]]}
        meets = {(o, D.deg(i, q[1], q[2]), D.deg(j, q[0], q[2])) for o, qs in D.orders.items() for q in qs for i in D.ctx[q[0]] for j in D.L(i, q[1])}
        self.zero = 0
        for n, i in s.ids.items():
            if i not in self.v and absent(n, facts, classes, meets): self.v[i] = 0.0; self.zero += 1
feed.Values = Pre; PRE = {}
total = {}
for k, line in enumerate(open(path)):
    if not lo <= k < hi: continue
    N = [set() for _ in range(31)]
    for t in line.split():
        i, j = map(int, t.split("-")); N[i].add(j); N[j].add(i)
    N = [frozenset(x) for x in N]; rng = np.random.default_rng(300+k); t1 = time.time()
    p = core.masses(rng, k % 2 == 1); G, gone = core.gram(rng, N, p, 3, 0.05)
    D = Data(N, p, G); D.zero_edges = gone; facts = feed.observe(D)
    assert set(facts) <= full, "outside"; PRE["facts"] = facts
    V = feed.feed(D, s, base, facts); V.base = base
    missing = [n for n, i in s.ids.items() if i not in V.v]
    if k == lo: print("not assigned", dict(Counter(kind(n) for n in missing)))
    out = {}
    for f in rows_a.ALL+rows_b.ALL+rows_b.ALL31:
        T = rows_a.Tally(); n0 = len(s.ids)
        try:
            f(D, s, V, T, *([False] if "real" in f.__code__.co_varnames[:f.__code__.co_argcount] else []))
            out[f.__name__] = (T.n, T.nz, T.worst)
        except Exception as e:
            out[f.__name__] = "FAILED "+repr(e)[:300]; 
            if len(sys.argv) > 5: traceback.print_exc()
        assert len(s.ids) == n0
    for q, v in out.items():
        a = total.setdefault(q, [0, 0, 0.0, 0])
        if isinstance(v, str): a[3] += 1; print("   ", q, v)
        else: a[0] += v[0]; a[1] += v[1]; a[2] = max(a[2], v[2])
    print("graph", k, "profiles", len(facts), "zero names", V.zero, "failed", [q for q, v in out.items() if isinstance(v, str)], round(time.time()-t1, 1), flush=True)
for q, a in total.items(): print(f"{q:20s} comparisons {a[0]:8d} nonzero {a[1]:7d} largest {a[2]:.1e} failed {a[3]}")
