"""C6: supply bounds for the events of one cell.  Own enumeration of all admissible neighbour lists, compared with
joint_counts.budget and joint_screen.budget for every admissible pair type with degrees 3..hi at (10,10,11)."""
import sys, time
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
sys.dont_write_bytecode = True
R = "../../../unequal"
sys.path.insert(0, R)
CAP = {3: Q(710, 640), 4: Q(10, 9), 5: Q(10, 9)}      # bound of 10 p for an event with that many neighbours in ONE context

@cache
def lists(marks, unmarked, bits, need_witness, lo, hi):
    """All subsets L of the target context that can be the neighbourhood of an event e which sees exactly the marked
    events in `bits`.  marks: tuple of (index, sees) for the marked events lying in the target, sees = set of marks (bit
    mask) adjacent to that marked event; unmarked: tuple of masks of the unmarked events; need_witness: marks (bit mask)
    of the third context not adjacent to e, which need a common neighbour in the target (maximality)."""
    ev = [("m", j, sees) for j, sees in marks] + [("u", n, m) for n, m in enumerate(unmarked)]
    out = {k: 0 for k in range(lo, hi + 1)}
    forced = {j for j, _ in marks if bits >> j & 1}
    ban = {j for j, _ in marks if not bits >> j & 1}
    # an unmarked w adjacent to e has no common mark with e (triangle)
    free = [t for t in ev if t[0] == "u" and not t[2] & bits]
    base = [t for t in ev if t[0] == "m" and t[1] in forced]
    # a marked target event in L that sees another mark also seen by e would be a triangle: type impossible
    for k in range(lo, hi + 1):
        r = k - len(base)
        if r < 0 or r > len(free):
            continue
        for c in combinations(free, r):
            L = base + list(c)
            if all(any(t[2] >> j & 1 for t in L) for j in (0, 1) if need_witness >> j & 1):
                out[k] += 1
    return out

def greedy(count, supply):
    left, tot = count, Q(0)
    for k in sorted(supply, reverse=True):
        t = min(left, supply[k]); tot += t * CAP[k]; left -= t
    return tot if not left else None

def group_bound(r, x, bits, count, lo, hi, witness=True):
    o, dest, edge, n = r
    home = (0, dest)
    res = []
    for y in range(3):
        if y == x: continue
        z = 3 - x - y
        marks = tuple((j, (1 << (1 - j)) if edge else 0) for j in (0, 1) if home[j] == y)
        unm = [0] * (o[y] - len(marks) - sum(n[y]))
        for m in (1, 2, 3): unm += [m] * n[y][m - 1]
        nw = sum(1 << j for j in (0, 1) if home[j] == z and not bits >> j & 1) if witness else 0
        res.append(greedy(count, lists(marks, tuple(unm), bits, nw, lo, hi)))
    return res

if __name__ == "__main__":
    import joint_screen as js, joint_counts as jc
    from joint_catalog import records
    t0 = time.time()
    tot = tight = 0
    for lo, hi in ((3, 4), (3, 5)):
        rows = js.screened(lo, hi)
        bad = ncells = 0
        for r in sorted(rows):
            o, dest, edge, n = r
            for x, bits, count in js.groups(r):
                own = group_bound(r, x, bits, count, lo, hi)
                assert None not in own
                own = min([Q(10 * count, 9)] + own)
                b = js.budget(r, x, bits, count, lo, hi)
                tot += 1; tight += b < Q(10 * count, 9)
                bad += b < own          # the program must not be stronger than the enumeration
                if b != own: bad += 0 if b > own else 1
                assert b == own, (r, x, bits, count, b, own)
            # joint_counts.cell_caps: only cells that see a mark, without the witness condition
            colours = (0, dest)
            for side in range(3):
                for mask in (1, 2, 3):
                    size = n[side][mask - 1]
                    if not size: continue
                    for target in range(3):
                        if target == side: continue
                        need = sum(1 for i, c in enumerate(colours) if c == target and mask >> i & 1)
                        free = o[target] - colours.count(target) - sum(m for b2, m in enumerate(n[target], 1) if b2 & mask)
                        ub = jc.budget(o[side], size, need, free, lo, hi)
                        res = [group_bound(r, side, mask, size, lo, hi, False)[k] for k, y in enumerate([y for y in range(3) if y != side]) if y == target]
                        assert ub == res[0], (r, side, mask, target, ub, res)
                        ncells += 1
        print("degrees", lo, hi, "types", len(rows), "violations", bad, "cell/target pairs", ncells)
    print("groups", tot, "with a bound below 10n/9:", tight, " time", round(time.time() - t0, 1))
