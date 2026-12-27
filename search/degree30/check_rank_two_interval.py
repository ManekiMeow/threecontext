"""Under the rank-two identities all global spectral inequalities reduce to one interval.

Suppress local profiles by passing empty tables, retaining only the scalar inequalities
and PSD blocks in the coupled, pencil, slope and walk layers. Every entry is affine.
"""

from fractions import Fraction as F
from math import lcm

from audit_h33 import psd_rank
from projections import Projected
import coupled
import walks


def check():
    s = Projected()
    coupled.apply(s, dim=True, local=True)
    walks.apply(s, True)
    ids = [s.ids["four", "sum", name] for name in "DCQ"] + [s.ids["four", "fifth"]]
    assert len(s.ids) == len(ids) + 1
    for D in (F(0), F(68749, 50000)):
        values = {0: F(1)}
        for j, x in zip(ids, [D, (F(155, 8) - D) / 2, F(20), F(9, 4)]):
            values[j] = x / 32

        def value(t):
            return sum(c * values[j] for j, c in t.items())

        for test in s.pos:
            assert value(test) >= 0, (D, test, value(test))
        for block in s.blocks:
            V = [[value(t) for t in row] for row in block]
            den = lcm(*(x.denominator for row in V for x in row))
            psd_rank([[int(x * den) for x in row] for row in V])
    print(
        "Both endpoints passed",
        len(s.pos),
        "inequalities and",
        sum(any(t for row in g for t in row) for g in s.blocks),
        "nonzero blocks",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    check()
