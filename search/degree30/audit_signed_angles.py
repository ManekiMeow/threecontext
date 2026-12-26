"""Exact controls for signed_angles on residual triples of lines."""

from fractions import Fraction as F
from math import lcm

from audit_h33 import psd_rank
from model import System

from signed_angles import build


def audit(x, y, z, dim, e=0):
    # Eight common trines plus three residual lines. A zero x or y
    # denotes absence of a signed eigenvalue of S.
    s = System()
    vals = {0: F(1)}

    def mom(xs, j):
        return sum(F(w) * F(v) ** j for w, v in xs)

    m = [(8, F(1, 2))] + [(F(1, len(z)), v) for v in z]

    def MM(xs):
        return [mom(xs, j) * s.one for j in range(8)]

    build(s, MM(m), MM(x), MM(y), F(e) * s.one, dim=dim)
    for key, i in s.ids.items():
        if not i:
            continue
        _, _, a, j = key
        vals[i] = mom([(w, abs(2 * v - 1)) for w, v in m if int(v < F(1, 2)) == a], j) / 9
        assert abs(vals[i]) <= 1

    def val(row):
        return sum(c * vals[i] for i, c in row.items())

    for i, eq in enumerate(s.eq):
        assert val(eq) == 0, (i, val(eq))
    for f in s.pos:
        assert val(f) >= 0
    for i, g in enumerate(s.blocks):
        M = [[val(x) for x in line] for line in g]
        den = lcm(*(x.denominator for line in M for x in line))
        psd_rank([[int(x * den) for x in line] for line in M])
    print("extra", e, "d19", dim, "blocks", len(s.blocks), "eq", len(s.eq))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for dim in (True, False):
        audit([(1, 1)], [(1, 1)], [0, F(3, 5), F(4, 5)], dim)
    audit([(1, F(1, 5))], [(1, 1)], [0, 0, F(3, 5)], False, F(4, 5))
    audit([], [(2, 1)], [0], False, 2)
