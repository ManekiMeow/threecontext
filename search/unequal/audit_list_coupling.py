"""Measure the exact freedom of mixed products in the lean list model.

Run with assertions. See JOINT_LIST_COUPLING.md for the completion argument.
"""

import argparse
from collections import Counter
from fractions import Fraction

import joint_five
from index_joint import trace
from joint_five_check import finish, parse
from joint_spectral import degrees


def rank(rows):
    pivots = {}
    for row in rows:
        a = {i: Fraction(c) for i, c in row.items() if c}
        while a:
            j = min(a)
            if j not in pivots:
                pivots[j] = {i: c / a[j] for i, c in a.items()}
                break
            v = a[j]
            for i, c in pivots[j].items():
                a[i] = a.get(i, 0) - v * c
                if not a[i]:
                    del a[i]
    return len(pivots)


def combine(terms):
    out = Counter()
    for w, row in terms:
        for i, c in row.items():
            out[i] += w * c
    return Counter({j: v for j, v in out.items() if v})


def check(case):
    args = parse().parse_args([case, "--cycles", "--triples", "--paths", "--frames",
                               "--conditional", "--variance", "--strata"])
    with trace():
        s = joint_five.model(case, unit=False)
    finish(s, args)
    columns = {j for k, j in s.ids.items() if k[0] == "quotient"}

    def part(row):
        return {j: v for j, v in row.items() if j in columns and v}

    assert not any(part(row) for row in s.eq)
    assert not any(part(row) for row in s.pos[:-2])
    assert rank(map(part, s.pos[-2:])) == 2
    key = ("quotient", "full", (10, 11, 10), (3, 3), (3, 3), 0)
    slope = [row.get(s.ids[key], 0) for row in s.pos[-2:]]
    assert slope == ([-1500, -3000] if case == "YZ" else [-3000, -4800])
    print(case, "one-coordinate scalar slopes", slope)
    resolve = []
    touched = Counter()
    for (name, fn, _), block in zip(s.blocks.origins[:-2], s.blocks[:-2], strict=True):
        rows = [part(r) for line in block for r in line]
        if any(rows):
            assert name in {"joint_quotient.py", "joint_neighbor_projection.py"}, (name, fn)
            touched[name, fn] += 1
            if (name, fn) == ("joint_quotient.py", "resolve"):
                resolve.extend(rows)
    assert rank(resolve) == len(columns)
    print(case, len(columns), "mixed coordinates, full column rank on resolve alone", dict(touched))

    changes = {}
    total = 0
    shared = []
    for o, block in zip(((10, 10, 11), (11, 10, 10)), s.blocks[-2:], strict=True):
        dd = degrees(s.views[o])
        assert len(block) == 4 + 2 * len(dd)
        for i, line in enumerate(block):
            for j, row in enumerate(line):
                if part(row):
                    assert min(i, j) < 2 and max(i, j) >= 4
                    assert part(row) == part(block[j][i])
        data = {(j, d, k): part(block[j][4 + 2 * h + k])
                for j in (0, 1) for h, d in enumerate(dd) for k in (0, 1)}
        for j in (0, 1):
            for k in (0, 1):
                assert not combine((1, data[j, d, k]) for d in dd)
        if o[0] == 11:
            for (j, d, k), row in data.items():
                assert row == data[1 - j, d[::-1], 1 - k]
        n = (4 if o[0] == 10 else 2) * (len(dd) - 1)
        assert rank(data.values()) == n
        total += n
        changes[o] = data
        j = 1 if o[0] == 10 else 0
        shared.append(combine((d[j] - 3, data[j, d, j]) for d in dd))
        print(o, len(dd), "degree classes,", n, "independent changes")
    assert shared[0] and shared[0] == shared[1]
    both = rank(row for data in changes.values() for row in data.values())
    assert both == total - 1
    print(case, "joint rank", both, "shared weighted entry confirmed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cases", nargs="+", choices=("YZ", "XYZ"))
    for name in p.parse_args().cases:
        check(name)
