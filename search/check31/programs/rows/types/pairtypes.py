"""Own enumeration of ordered pair types for sizes (10,10,11), degrees 3..5.

Definition.  A physical order (P0,P1,P2) of the three contexts with sizes (a,b,c).
First mark i in P0.  Second mark j in P0 (dest 0) or in P1 (dest 1).  For every context the numbers of
events other than the marks that are adjacent only to i, only to j, to both.  For dest 1 the bit i~j.
Nothing of the audited program is imported here.

Conditions used (each proved in report.md):
 N1  every degree towards a single context lies in 3..5, and the lists of one event into two contexts of
     sizes y,z satisfy  d_y + d_z <= y+z-11.
 N2  marks in different contexts: adjacent iff no common neighbour.
 N3  marks in one context: lists into one target are different;  N_y(i) in N_y(j) iff N_z(j) in N_z(i).
 N4  marks in one context, u = union into y, h = common into z, h>0:
     u+h <= y+z-11 and h different lists of size 3..5 fit into y-u places.
"""
from itertools import permutations
from math import comb

SIZES = (10, 10, 11)


def family(home, target):
    if home == 11:
        return "X"
    return "Y" if target == 11 else "Z"


def event_ok(home, targets, degs, case):
    y, z = targets
    dy, dz = degs
    if not (3 <= dy <= 5 and 3 <= dz <= 5):
        return False
    if dy + dz > y + z - 11:
        return False
    fam = {family(home, t) for t, d in zip(targets, degs) if d == 5}
    if case == "34":
        return not fam
    plain = case.removesuffix("55")
    if not fam <= set(plain):
        return False
    if case.endswith("55") and home == 10 and fam and fam != {"Y", "Z"}:
        return False
    return True


def lists(n):
    return sum(comb(n, k) for k in (3, 4, 5))


def rectangle(y, z, u, h):
    """u events of the context of size y miss h events of the one of size z completely."""
    if u == 0 or h == 0:
        return True
    return u + h <= y + z - 11 and lists(y - u) >= h


def same(order, case):
    a, y, z = order
    for iy in range(3, 6):
        for iz in range(3, 6):
            if not event_ok(a, (y, z), (iy, iz), case):
                continue
            for jy in range(3, 6):
                for jz in range(3, 6):
                    if not event_ok(a, (y, z), (jy, jz), case):
                        continue
                    for my in range(0, min(iy, jy) + 1):
                        for mz in range(0, min(iz, jz) + 1):
                            pi, pj, qi, qj = iy - my, jy - my, iz - mz, jz - mz
                            if pi + pj + my > y or qi + qj + mz > z:
                                continue
                            if pi == pj == 0 or qi == qj == 0:
                                continue
                            if (pi > 0) != (qj > 0) or (pj > 0) != (qi > 0):
                                continue
                            if not rectangle(y, z, pi + pj + my, mz):
                                continue
                            if not rectangle(z, y, qi + qj + mz, my):
                                continue
                            yield order, 0, False, ((0, 0, 0), (pi, pj, my), (qi, qj, mz))


def cross(order, case):
    a, b, c = order
    for ib in range(3, 6):
        for ic in range(3, 6):
            if not event_ok(a, (b, c), (ib, ic), case):
                continue
            for ja in range(3, 6):
                for jc in range(3, 6):
                    if not event_ok(b, (a, c), (ja, jc), case):
                        continue
                    for m in range(0, min(ic, jc) + 1):
                        if ic + jc - m > c:
                            continue
                        e = m == 0
                        yield order, 1, e, ((0, ja - e, 0), (ib - e, 0, 0), (ic - m, jc - m, m))


def types(case):
    out = set()
    for order in set(permutations(SIZES)):
        out |= set(same(order, case))
        out |= set(cross(order, case))
    return out


CASES = ("34", "X", "Y", "Z", "XY", "XZ", "YZ", "XYZ", "YZ55", "XYZ55")

if __name__ == "__main__":
    for case in CASES:
        t = types(case)
        print(case, len(t), {(o, k): sum(1 for r in t if r[0] == o and r[1] + r[2] == k)
                             for o in sorted(set(permutations(SIZES))) for k in range(3)})
