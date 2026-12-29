"""Rows of the area in the model with the complete catalogue of a case, on graphs with fives in all three directions.
usage: xyz_swapped.py CASE limit_seconds [first last [graph file]]
Data: the first 20 graphs of simplex/g_7.txt, or the graphs first..last-1 of the file (default simplex/cov.txt)."""
import json, sys, time
from collections import defaultdict
import load, joint_five
from compare import run
from config import formal
from cover import profiles_of
CTX = [list(range(10)), list(range(10, 20)), list(range(20, 31))]
case, limit = sys.argv[1], float(sys.argv[2]); t0 = time.time()
full = joint_five.records(case)
bank = load.make(full, quiet=False)
graphs = [[tuple(map(int, t.split("-"))) for t in l.split()] for l in open("../simplex/g_7.txt")]
store = [[tuple(e) for e in g] for g in json.load(open("planted.json"))]
prof = [profiles_of(CTX, g) for g in store]
order, have = [], set()
inside = []
while inside:
    k = max(inside, key=lambda i: len(prof[i]-have))
    if not prof[k]-have: break
    order.append(k); have |= prof[k]
print("planted graphs inside the catalogue", len(inside), "of", len(store), "greedy", len(order), "profiles", len(have), "of", len(full), flush=True)
gr2 = [[tuple(map(int, t.split("-"))) for t in l.split()] for l in open(sys.argv[5] if len(sys.argv) > 5 else "../simplex/cov.txt")]
work = [("max", i, graphs[i]) for i in range(20)] if len(sys.argv) < 4 else [("cov", i, gr2[i]) for i in range(int(sys.argv[3]), min(int(sys.argv[4]), len(gr2)))]
tot = defaultdict(lambda: [0, 0, 0, 0.0]); seen = set(); n = 0
for name, i, g in work:
    if time.time()-t0 > limit: break
    pr = profiles_of(CTX, g)
    if not pr <= full: print(name, i, "outside"); continue
    try: cfg = formal(CTX, g, 7000+i)
    except AssertionError as e: print(name, i, "no data", e); continue
    st = run(cfg, bank=bank, verbose=False); n += 1; seen |= pr
    for key, a in st.items():
        b = tot[key]; b[0] += a[0]; b[1] += a[1]; b[2] += a[2]; b[3] = max(b[3], a[4])
    bad = [key for key, a in st.items() if a[4] > 1e-9]
    print(name, i, "max dev", f"{max(a[4] for a in st.values()):.1e}", "bad", bad, round(time.time()-t0, 1), flush=True)
print(case, "graphs", n, "profiles seen", len(seen), "of", len(full))
for k in sorted(tot): a = tot[k]; print(f"{k[0]}:{k[1]} {k[2]} rows {a[0]} nonzero {a[1]} entries {a[2]} dev {a[3]:.1e}")
