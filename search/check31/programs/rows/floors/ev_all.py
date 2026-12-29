"""All admissible pair types with degrees 3..5: per-type rows against own formulas, with random values for every coordinate."""
import sys, time, random
from ev_core import *
import unequal, joint_counts, joint_density, joint_middle, joint_spectral, joint_swapped, joint_incidence
import joint_refine, joint_population, joint_covariance, joint_screen, joint_strength, joint_catalog
from math import comb
from fractions import Fraction as Q
t0 = time.time()
types = joint_screen.screened(3, 5)
print("types", len(types), round(time.time() - t0, 1), flush=True)
src = open("ev_rows.py").read()
rec_src = src[src.index("class Rec(list):"):src.index("s = unequal.build(")]
exec(rec_src)
s = unequal.build((10, 10, 11), types, twice=False, star=False)
print("base built", round(time.time() - t0, 1), "ids", len(s.ids), flush=True)
s.dedup = lambda: None
REC = {}
def run(name, f, *a, **k):
    s.pos, s.eq, s.blocks = Rec(), Rec(), Rec()
    out = f(s, *a, **k); REC[name] = (s.pos, s.eq, s.blocks); return out
def loc(s):
    for o, v in s.views.items(): joint_counts.local(s, v, 3, 5, True)
run("counts", loc)
run("screen", joint_screen.apply, 3, 5) if False else None
# joint_screen.apply demands that no new coordinates appear: create the second moments first
for o, v in s.views.items():
    for dest in (0, 1):
        for p in v.rows(dest): joint_covariance.moment(s, o, p); joint_covariance.moment(s, o, p, True); joint_spectral.pair(s, o, p, "product")
    for d in sorted({p.degree() for p in v.rows(0)}):
        for h in ("r", "t", "second"): joint_spectral.root(s, o, d, h)
run("screen", joint_screen.apply, 3, 5)
s.spectral_traces = [s.one]
run("floors", joint_strength.floors)
rng = random.Random(7)
val = {i: rng.uniform(.5, 1.5) for i in range(len(s.ids))}
def ev(form): return sum(c * val[i] for i, c in form.items() if c)
D, info = {}, {}
for o, v in s.views.items():
    for dest in (0, 1):
        for p in v.rows(dest):
            t = (o, dest, bool(p.edges), p.counts); info[t] = p
            k = 3 + len(p.cells)
            g = np.array([[ev(p.g[a][b]) for b in range(k)] for a in range(k)])
            D[t] = dict(r=ev(p.r), g=g, prod=ev(joint_spectral.pair(s, o, p, "product")), ii=ev(joint_covariance.moment(s, o, p)))
assert set(D) == set(types), (len(D), len(types))
# in this test 10*E[ind] and the state entry are the same form
csrc = open("ev_claims.py").read()
a0 = csrc.index("F = Q\n"); a1 = csrc.index("# conditional claims, by a direct loop over roots")
exec(csrc[a0:a1])
got = defaultdict(list)
for name in ("counts", "screen", "floors"):
    for tag, row in REC[name][0].log:
        got[tag[0]].append(ev(row) if row else 0.0)
for l in sorted(set(got) | set(clm)):
    x, y = np.sort(np.array(got.get(l, []), float)), np.sort(np.array(clm.get(l, []), float))
    if len(x) == len(y): print(l, len(x), "max dev", abs(x - y).max() if len(x) else 0)
    else: print(l, "rows", len(x), "claims", len(y))
x, y = np.sort(got["joint_screen.py", 203]), np.sort(got["joint_counts.py", 68])
print("203 rows", len(x), "68 rows", len(y))
import pickle; pickle.dump(sorted(types), open("types35.pkl", "wb"))
print("time", round(time.time() - t0, 1))
