"""Exact boundary examples and malformed inputs for audit_five.py."""

import argparse
import gzip
import json
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path
from types import SimpleNamespace

from audit_five import Supports, expand, replay, unique


def system(n, eq, pos, *blocks):
    return SimpleNamespace(one={0: 1}, ids={i: i for i in range(n)}, eq=eq, pos=pos, blocks=blocks)


def rejects(why, func, *args, **kwargs):
    try:
        func(*args, **kwargs)
    except ValueError as exc:
        if why not in str(exc):
            raise
    else:
        raise AssertionError(f"failed to reject {why}")


def boundary():
    # 3x=1, G=[[x, y], [y, 2x]], y = ±sqrt(2)/3 on the boundary.
    # The second block permits unbounded u >= 0 and forces v = 0.
    s = system(
        7,
        [{0: -1, 1: 3}, {1: 1, 2: -1, 3: -7}],
        [{2: 1, 4: -11}, {2: -1, 4: 11}],
        [[{1: 1}, {2: 1}], [{2: 1}, {1: 2}]],
        [[{5: 1}, {6: 1}], [{6: 1}, {}]],
    )
    h = Supports(7)
    for _ in range(4):
        h.sweep(s)
    up, down = h.h
    assert h.zeros() == 1 and up[6] == down[6] == 0
    assert up[5] is None and down[5] == 0
    assert h.maximum([(5, 1)]) is None and h.maximum([(5, -1)]) == 0
    assert h.maximum([(5, 0), (6, -1)]) == 0
    d = h.D
    assert 0 < 3 * up[1] - d < 3 and 0 < d + 3 * down[1] < 3
    # Squaring exact integers checks both endpoints with no approximate roots.
    for b in (up[2], down[2]):
        assert 0 < 9 * (b - 3) ** 2 < 2 * d**2 < 9 * b**2
    for b in (up[4], down[4]):
        assert 0 < 33**2 * (b - 2) ** 2 < 2 * d**2 < 33**2 * b**2
    for b in (21 * up[3] - d, 21 * down[3] + d):
        assert 0 < (b - 42) ** 2 < 2 * d**2 < b**2

    # Negative and positive non-dyadic endpoints in a single row.
    for t in (Q(-3, 5), Q(4, 7)):
        box = Supports(2)
        row = {0: -t.numerator, 1: t.denominator}
        box.restrict(row, 1)
        box.restrict(row, -1)
        assert box.h[0][1] - 1 == -box.h[1][1] < t * d < box.h[0][1]


def factors():
    s = system(
        4, [{0: -2, 1: 1, 2: 1}], [{0: 3, 2: -1, 3: 1}], [[{1: 1}, {2: 1}], [{2: 1}, {3: 1}]]
    )
    cert = {"equalities": [-7], "nonnegative": [5], "factors": [[[2], [-3, 4]]]}
    # LL^T = [[4,-6],[-6,25]], so the off-diagonal contributes -12 x_2.
    assert expand(s, cert) == [29, -3, -24, 30]
    for key, bad, why in (
        ("equalities", [True], "scalar weight"),
        ("nonnegative", [-1], "scalar weight"),
        ("nonnegative", [], "array"),
        ("factors", [[[2], [1, 0.5]]], "noninteger factor"),
        ("factors", [[[2], [1]]], "array"),
        ("extra", [1], "keys"),
    ):
        rejects(why, expand, s, {**cert, key: bad})
    rejects("duplicate", json.loads, '{"x": 1, "x": 2}', object_pairs_hook=unique)
    bad = deepcopy(s)
    bad.blocks[0][0][1] = {2: -1}
    rejects("asymmetric", expand, bad, cert)
    bad = deepcopy(s)
    bad.eq[0][4] = 2
    rejects("coefficient", expand, bad, {**cert, "equalities": [0]})


def interval_only():
    one, a, minus = {0: 1}, {1: 1}, {0: -1}
    s = system(2, [{0: -1, 1: 3}], [], [[one, one, a], [one, one, minus], [a, minus, one]])
    # v=(1,-1,-1), v^T G v = -1-2x. At x=1/3 only interval replay succeeds.
    cert = {"equalities": [0], "nonnegative": [], "factors": [[[1], [-1, 0], [-1, 0, 0]]]}
    d = Supports.D
    assert replay(s, cert, compare=True) == (-1, 20, 0, -d - 2 * (d // 3))
    rejects("absolute bound", replay, s, cert, both=True)
    s.eq[0] = {0: 1, 1: 2}
    rejects("interval bound (0)", replay, s, cert)


def extended():
    """Run the full optional row assembly with zero direct weights on the new rows."""
    import joint_five
    from joint_five_check import finish, parse

    args = parse().parse_args(["34", "--localize", "--cycles", "--triples", "--paths"])
    s = joint_five.model("34")
    finish(s, args)
    with gzip.open(Path(__file__).with_name("joint_five_34.json.gz"), "rt") as f:
        cert = json.load(f, object_pairs_hook=unique)
    for k, rows in (("equalities", s.eq), ("nonnegative", s.pos)):
        count = len(rows) - len(cert[k])
        assert count > 0
        cert[k].extend([0] * count)
    old = len(cert["factors"])
    assert old < len(s.blocks)
    for block in s.blocks[old:]:
        cert["factors"].append([[0] * (i + 1) for i in range(len(block))])
    c, e, _, upper = replay(s, cert, both=True, compare=True)
    assert (c, e) == (-95726897408320852025389, 89195047382248321685590)
    assert upper <= -91583497427105933189500177614878779453
    print(
        "Extended 34 passed",
        len(s.eq),
        "equations,",
        len(s.pos),
        "inequalities,",
        len(s.blocks),
        "blocks",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--paths", action="store_true", help="also check the extended 34 model")
    args = p.parse_args()
    boundary()
    factors()
    interval_only()
    print(
        "Signed and irrational endpoints, zero row, factors, malformed inputs and strict sign passed."
    )
    if args.paths:
        extended()
