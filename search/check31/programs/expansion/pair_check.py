"""E2.  Own enumeration of the pair types from the FOUR conditions as they are worded in the report (not from
../rows/types/pairtypes.py), compared (i) with joint_five.records(case), (ii) stage by stage with the filters of
profiles.catalog, joint_catalog.keep / prune, joint_screen.direct / valid / prune.
The author's modules are used as data only."""
import sys
from itertools import permutations
R = "../../../unequal"
sys.path.insert(0, R)
sys.dont_write_bytecode = True
import joint_five, joint_catalog, joint_screen, profiles

CASES = ("34", "X", "Y", "Z", "XY", "XZ", "YZ", "XYZ", "YZ55", "XYZ55")


def fam(a, targets, degs):
    out = set()
    for t, d in zip(targets, degs):
        if d == 5:
            out.add("X" if a == 11 else "Y" if t == 11 else "Z")
    return out


def event_types(a, b, c, case, hi=5):
    """(1): i+j <= b+c-11, and the case label."""
    out = []
    for i in range(3, hi + 1):
        for j in range(3, hi + 1):
            if i + j > b + c - 11:
                continue
            f = fam(a, (b, c), (i, j))
            if case is not None:
                if case == "34" and f:
                    continue
                if case != "34" and not f <= set(case) - set("5"):
                    continue
                if case.endswith("55") and a == 10 and f not in (set(), {"Y", "Z"}):
                    continue
            out.append((i, j))
    return out


def four(case, hi=5):
    out = set()
    for a, b, c in set(permutations((10, 10, 11))):
        T = event_types(a, b, c, case, hi)
        # (3),(4): two events i,j of the context of size a; x,y,z = private i, private j, common
        for i1, i2 in T:
            for j1, j2 in T:
                for h1 in range(min(i1, j1) + 1):
                    for h2 in range(min(i2, j2) + 1):
                        x1, y1, x2, y2 = i1 - h1, j1 - h1, i2 - h2, j2 - h2
                        u1, u2 = x1 + y1 + h1, x2 + y2 + h2
                        if u1 > b or u2 > c:
                            continue
                        if x1 + y1 == 0 or x2 + y2 == 0:            # equal lists
                            continue
                        if (x1 == 0) != (y2 == 0) or (y1 == 0) != (x2 == 0):   # inclusion reverses
                            continue
                        if h2 and (b - u1 < 3 + (h2 >= 2) or u1 + h2 > b + c - 11):
                            continue
                        if h1 and (c - u2 < 3 + (h1 >= 2) or u2 + h1 > b + c - 11):
                            continue
                        out.add(((a, b, c), 0, False, ((0, 0, 0), (x1, y1, h1), (x2, y2, h2))))
        # (2): i in the context a, j in the context b
        for ib, ic in T:
            for ja, jc in event_types(b, a, c, case, hi):
                for h in range(min(ic, jc) + 1):
                    if ic + jc - h > c:
                        continue
                    e = h == 0
                    out.add(((a, b, c), 1, e, ((0, ja - e, 0), (ib - e, 0, 0), (ic - h, jc - h, h))))
    return out


for case in CASES:
    mine, theirs = four(case), joint_five.records(case)
    print(f"{case:6s} four conditions {len(mine):5d}  joint_five.records {len(theirs):5d}  equal {mine == theirs}", flush=True)

for lo, hi in ((3, 4), (3, 5)):
    mine = four(None, hi)
    raw = profiles.catalog((10, 10, 11), lo, hi)
    kept = {r for r in raw if joint_catalog.keep(r, lo, hi)}
    pr = joint_catalog.prune(kept)
    di = {r for r in pr if joint_screen.direct(r)}
    va = {r for r in di if joint_screen.valid(r, lo, hi)}
    fin = joint_catalog.prune(va)
    print("degrees", lo, hi, "four", len(mine), "catalog", len(raw), "keep", len(kept), "prune", len(pr),
          "direct", len(di), "valid", len(va), "prune", len(fin), "| catalog==four", raw == mine, " final==four", fin == mine)
    # without the minimality/maximality switch of the catalogue, for information
    raw2 = profiles.catalog((10, 10, 11), lo, hi, False)
    print("   catalogue without maximality:", len(raw2))
# what direct/valid use for these degrees: the smallest value of upper(), needed: the filters are necessary conditions anyway
from fractions import Fraction as Q
vals = {}
for o in set(permutations((10, 10, 11))):
    for d in ((i, j) for i in range(3, 6) for j in range(3, 6) if i + j <= o[1] + o[2] - 11):
        vals[o, d] = joint_screen.upper(o, d)
for k in sorted(vals):
    print("   upper", k, vals[k], float(vals[k]))
# in which single conditions would the count change if dropped
