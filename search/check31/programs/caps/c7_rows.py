"""C7: which rows do mixed_high_budget / _pair / _tens and mixed_low_reverse add at degrees 3..5?
All 2420 admissible types (case XYZ, no direction excluded).  The four functions only read p.r, p.g, p.degree() and view lists."""
import sys, time
sys.dont_write_bytecode = True
R = "../../../unequal"
sys.path.insert(0, R)
import joint_screen
from unequal import build
import mixed_high_budget, mixed_high_pair, mixed_high_tens, mixed_low_reverse
t0 = time.time()
rows = joint_screen.screened(3, 5)
s = build((10, 10, 11), rows, twice=False, star=False)
print("types", len(rows), "variables", len(s.ids), "rows", len(s.eq), len(s.pos), "time", round(time.time() - t0, 1), flush=True)
degs = {o: sorted({p.degree() for p in v.pairs.values()}) for o, v in s.views.items()}
print("degree pairs", degs)
print("(5,5) at the eleven present:", (5, 5) in degs[11, 10, 10])
for mod in (mixed_high_budget, mixed_high_pair, mixed_high_tens, mixed_low_reverse):
    e, p, b, n = len(s.eq), len(s.pos), len(s.blocks), len(s.ids)
    mod.apply(s)
    new = [dict((k, v) for k, v in f.items() if v) for f in s.pos[p:]]
    print(mod.__name__, "new equations", len(s.eq) - e, "blocks", len(s.blocks) - b, "variables", len(s.ids) - n, "rows", new)
    assert len(s.eq) == e and len(s.blocks) == b and len(s.ids) == n and all(set(f) == {0} and f[0] > 0 for f in new)
print("time", round(time.time() - t0, 1))
