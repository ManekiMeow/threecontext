"""Small rational boundary cases for the exact interval verifier."""

from fractions import Fraction as Q
from types import SimpleNamespace
from joint_intervals import Bounds


def run():
    # x=10/11 and [[x,y],[y,x/9]] PSD (scale by 9). z has zero diagonal.
    S = SimpleNamespace(
        one={0: 1},
        ids=range(5),
        pos=[{2: 1, 4: -11}, {2: -1, 4: 11}],
        eq=[{0: 10, 1: -11}],
        blocks=[[[{1: 9}, {2: 9}, {3: 1}], [{2: 9}, {1: 1}, {}], [{3: 1}, {}, {}]]],
    )
    b = Bounds(S)
    b.refine(4)
    for sign in (-1, 1):
        for j, t in enumerate([1, Q(10, 11), sign * Q(10, 33), 0, sign * Q(10, 363)]):
            assert b.lo[j] <= b.D * t <= b.hi[j]
            assert min(abs(b.D * t - b.lo[j]), abs(b.D * t - b.hi[j])) < 2
    assert b.zeros() == [3]
    assert b.upper({0: -1, 1: 1}) < 0
    assert b.upper({0: -10, 1: 11}) >= 0
    assert b.upper({0: 10, 1: -11}) >= 0
    print("Both rational boundary points retained and zero diagonal propagated")


if __name__ == "__main__":
    run()
