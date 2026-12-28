"""Pay the error of selecting cells with small positive real overlaps."""

import json

import tt_centered as base
import tt_centered46 as end
from tt_centered import F, UNIT, V, log_low, margin, qmin, sector, split


def leaf_bound(box, tree, err, lam, bound):
    if len(tree) == 2:
        return min(leaf_bound(b, t, err, lam, bound) for b, t in zip(split(box), tree, strict=True))
    assert len(tree) == (6 if bound == 320 else 7)
    _, b, _, _, g, gamma, *_ = [F(z, UNIT) for z in tree]
    l, r, _, _ = box
    cost = (2 * (1 + r) + 9 * (1 - 2 * l)) / qmin(box)
    assert 0 < err * cost < 1
    penalty = err * (
        cost / (1 - err * cost) + 2 * abs(b) + g * (1 - 2 * l + 2 * (r - l) + err) + 4 * lam
    )
    slack = margin(box, b, g, gamma) + log_low(F(320, bound)) - penalty
    assert slack > 0
    return slack


def check():
    base.check_constants()
    for module, minimum, err, lam, bound in (
        (base, 47, F(15, 10**6), 9, 320),
        (end, 46, F(5, 10**7), 30, 276),
    ):
        box = module.BOX
        l, r, _, u = box
        assert F(2431, 90000) - 2 * err > sector(F(8, 9))
        assert F(minimum - 16, 81) - err > l > F(7, 20)
        assert r == F(1, 2) and V(l, u) + err * (1 - 2 * l) < 0
        assert 1 + l - 8 * u > 0 and qmin(box) > 0
        tree = json.loads(module.FILE.read_text())
        n, rows, _ = module.check(box, tree)
        gap = leaf_bound(box, tree, err, lam, bound)
        print(
            minimum,
            "cells,",
            n,
            "boxes,",
            rows,
            "intervals, residual log margin >",
            10**9 * gap // 1,
            "/ 10^9",
        )
    assert 2 * 47 * F(15, 94 * 10**6) == F(15, 10**6)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
