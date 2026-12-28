"""Reverse and onward costs for a two-neighbor event."""

import gzip
import json
import sys
from itertools import combinations_with_replacement
from pathlib import Path

from mixed_low import check, proj, propose, small
from unequal import total

FILE = Path(__file__).with_suffix(".json.gz")
# Strict lower costs, in thousandths.
REVERSE = (0, 1150, 510, 380, 378, 443, 602, 868, 1243, 1616)
# Lower cost and upper probability, both in thousandths.
OPPOSITE = {1: (1110, None), 2: (590, 81), 3: (398, 93)}
MISSED = {4: (574, 86), 5: (403, 94)}


def charge(s, bound, y=5):
    mass = total(s.var("p", i) for i in [0, y, y + 1])
    s.pos.append(9000 * mass - (3000 - bound) * s.one)
    return s


def local():
    for r in range(1, 10):
        counts = [
            ([1, 3], 10 - r),
            ([2, 4], r - 1),
            ([0, 2, 4], r),
            ([0, 1, 3], 11 - r),
        ]
        s = small((None,) * 4, (None,) * 4, counts=counts)
        yield f"reverse-{r}", charge(s, REVERSE[r])
    for name, table in [("opposite", OPPOSITE), ("missed", MISSED)]:
        for i, (bound, cap) in table.items():
            C = (i, None, None, None) if name == "opposite" else (None,) * 4
            sizes = [] if name == "opposite" else [([9, 10, 11], i)]
            s = small((None,) * 4, C, counts=sizes)
            yield f"{name}-{i}", charge(s, bound)
            if cap:
                s = small((None,) * 4, C, counts=sizes)
                s.pos.append(1000 * s.var("p", 0) - cap * s.one)
                yield f"{name}-{i}-cap", s


def high():
    for r, t in combinations_with_replacement(range(4, 9), 2):
        if not 12 <= r + t <= 14:
            continue
        for k in range(r + t - 11, min(5, r)):
            A = (11 - r - t + k, r - 1 - k, t - 1 - k, k)
            s = small(A, (None,) * 4, 10)
            if r + t == 12:
                charge(s, 1045, 1 + sum(i > 0 for i in A))
            yield f"high-{r}{t}{k}", s


def shared(r, t=None, k=None):
    """x,x' see y,z and y,w. Optionally mark z contacts to all of A."""
    groups = [(1, 3), (1, 5)]
    if t is None:
        groups.extend([(10 - r, 0), (r - 2, 1)])
    else:
        counts = [10 - r - t + k, r - 1 - k, t - k, k - 1]
        groups.extend((n, i) for i, n in enumerate(counts) if n)
    b = len(groups)
    groups.extend([(1, 1), (1, 2), (1, 4), (None, 0), (None, 0)])
    classes = [range(b), range(b, b + 4), range(b + 4, b + 5)]

    def edge(i, j):
        i, j = sorted((i, j))
        if any(i in J and j in J for J in classes):
            return 0
        if j == b + 4:
            return None
        if i < 2 or j == b or (j == b + 1 and t is not None):
            return int(bool(groups[i][1] & groups[j][1]))
        return None

    return proj(classes, [n for n, i in groups], edge)


def branches():
    for r in [7, 8, 9]:
        yield f"path-{r}", shared(r)
    for r, t in [(6, i) for i in range(5, 10)] + [(5, i) for i in range(7, 10)]:
        for k in range(r + t - 10, min(r - 1, t) + 1):
            yield f"path-{r}{t}{k}", shared(r, t, k)


def cases():
    yield from local()
    yield from high()
    yield from branches()


def apply(s, *, maximal=True):
    """Add all degree and cost cuts on the existing directed edge coordinates."""
    for (a, b, c), v in s.views.items():
        rows = list(v.rows(1))
        for p in rows:
            if not p.edges:
                continue
            k, m = p.degree()
            h = c - m
            if k not in (1, 2):
                continue
            lower = 0
            mass = p.g[1][1] + p.g[2][2]
            if h <= 3:
                lower = 914 if k == 1 else 1088
            if k == 2:
                j = p.cell(1, 1)
                mass = mass + p.g[j][j]
                if a == 10:
                    r = p.degree(1)[0]
                    if r == 10:
                        s.eq.append(p.r)
                        continue
                    lower = max(lower, REVERSE[r])
                if maximal:
                    for L, idx in ((OPPOSITE, m), (MISSED, h)):
                        if idx not in L:
                            continue
                        cost, cap = L[idx]
                        lower = max(lower, cost)
                        if cap is not None:
                            s.pos.append(cap * p.r - 100 * p.g[1][1])
            if lower:
                s.pos.append((1000 * (1 + k) - lower) * p.r - 900 * mass)
        if a == b == 10:
            twos = [p for p in rows if p.edges and p.degree()[0] == 2]
            for m in sorted({p.degree()[1] for p in twos}):
                s.pos.append(
                    total(
                        (6 - p.degree(1)[0]) * p.r for p in twos if p.degree()[1] == m
                    )
                )
            s.pos.append(
                s.one - a * b * total((2 * p.degree(1)[0] - 11) * p.r for p in twos)
            )
            s.pos.append(
                s.one
                - 2 * a * b * total(p.r for p in rows if p.edges and p.degree()[0] == 1)
            )
            s.pos.append(
                s.one - 2 * a * total(p.r for p in rows if p.degree()[1] >= c - 3)
            )


def run(generate=False):
    if generate:
        data = {}
    else:
        with gzip.open(FILE) as f:
            data = json.load(f)
    count = 0
    for name, s in cases():
        if generate:
            cert = propose(s)
            if cert is None:
                raise ValueError(name)
            data[name] = cert
        else:
            cert = data.pop(name)
        check(s, cert)
        count += 1
    if generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
        )
    elif data:
        raise ValueError("unexpected proof data")
    print(count, "verified reverse cost tests")


if __name__ == "__main__":
    run("--generate" in sys.argv)
