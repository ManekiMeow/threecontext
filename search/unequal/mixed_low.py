"""At most one of twenty events misses three positions on the third side."""

import gzip
import json
import sys
from itertools import combinations
from pathlib import Path

from mixed_high_leaf import check
from mixed_high_seven import propose
from unequal import Bank, Form, total

FILE = Path(__file__).with_suffix(".json.gz")


def proj(classes, n, edge, widths=(), counts=()):
    """Three-context Gram, path zeros from allowed edges."""
    d = [h for h, H in enumerate(classes) for i in H]
    ids = range(len(n))
    cols = range(3)
    # The Bank supplies deduplication. No size information enters via Bank.
    s = Bank((10, 10, 11))

    def p(i):
        return s.var("p", i)

    def bare(i, j):
        if i == j:
            return p(i)
        if edge(i, j) == 0:
            return Form()
        return s.var("u", *sorted((i, j)))

    sup = {
        (i, h): ([i] if d[i] == h else [v for v in J if edge(i, v) != 0])
        for h, J in enumerate(classes)
        for i in ids
    }

    def gram(x, y):
        if x is None:
            return s.one if y is None else p(y[0])
        if y is None:
            return p(x[0])
        (i, h), (j, k) = x, y
        if h == k:
            if d[i] == h or d[j] == k:
                return bare(i, j)
            if edge(i, j) == 1 or all(
                edge(i, v) == 0 or edge(j, v) == 0 for v in classes[h]
            ):
                return Form()
        elif d[i] == h:
            return gram((i, k), y)
        elif d[j] == k:
            return gram(x, (j, h))
        elif (i == j and n[i] == 1) or all(
            edge(a, b) == 0 for a in sup[x] for b in sup[y]
        ):
            return Form()
        return s.var("g", *sorted((x, y)))

    v = [None] + [(i, h) for i in ids for h in cols]
    pivots = [max(J, key=lambda i: n[i] if n[i] is not None else 10) for J in classes]
    W = [None] + [(i, h) for i in ids if i not in pivots for h in cols]
    s.blocks.append([[gram(x, y) for y in W] for x in W])
    for i in ids:
        h, k = [z for z in cols if z != d[i]]
        if n[i] is not None:
            s.pos.append(n[i] * s.one - 9 * p(i))
            if n[i] > 1:
                s.pos.append((n[i] - 1) * p(i) - 8 * gram((i, h), (i, k)))
    for J in classes:
        for h in cols:
            for x in v:
                s.eq.append(gram(x, None) - total(gram(x, (u, h)) for u in J))

    def count(u, size):
        h, k = [z for z in cols if z != d[u[0]]]
        mass = total(p(j) for j in u)
        s.pos.append(size * s.one - 9 * mass)
        s.pos.append(
            (size - 1) * mass - 8 * total(gram((i, h), (j, k)) for i in u for j in u)
        )

    # When a context width is provided, finite group counts there are exact.
    for width, J in zip(widths, classes):
        if width is None:
            continue
        for r in range(1, len(J)):
            for u in combinations(J, r):
                outside = [j for j in J if j not in u]
                if all(n[j] is not None for j in outside):
                    count(u, width - sum(n[j] for j in outside))
    for u, size in counts:
        count(u, size)
    s.dedup()
    return s


def small(A, C, B=None, widths=(), counts=()):
    """A counts by masks 0-3 exclude x. C counts by masks 0-3.

    B has y,z and an unmarked group. Edges x to all of C0 may be added."""
    ax = [j for j, z in enumerate(A) if z != 0]
    cx = [j for j, z in enumerate(C) if z != 0]
    a = 1 + len(ax)
    b = a + 3
    c = b + len(cx)
    n = [1] + [A[i] for i in ax] + [1, 1, B - 2 if B else None] + [C[j] for j in cx]
    tags = [3] + ax + [1, 2, 0] + cx
    classes = [range(a), range(a, b), range(b, c)]

    def edge(i, j):
        i, j = sorted((i, j))
        if i < a:
            if j < a:
                return 0
            if j < b:
                if j == b - 1:
                    return None if i else 0
                return int(bool(tags[i] & tags[j]))
            if not i:
                return int(tags[j] == 0)
            return 0 if tags[i] & tags[j] else None
        if i < b:
            if j < b:
                return 0
            if i == b - 1:
                return None
            return int(bool(tags[i] & tags[j]))
        return 0

    return proj(classes, n, edge, widths, counts)


def leaf():
    """A: x, neighbors of y except x, others. T: y, others. C: X, Y."""
    classes = [range(3), range(3, 5), range(5, 7)]

    def edge(i, j):
        i, j = sorted((i, j))
        if any(i in J and j in J for J in classes):
            return 0
        if not i:
            return int(j in (3, 5))
        if i in (1, 2):
            if j == 3:
                return int(i == 1)
            if j == 6 and i == 1:
                return 0
            return None
        if i == 3:
            return int(j == 6)
        return None

    return proj(classes, [1, None, None, 1, None, None, 3], edge)


def coupled(h, first=None, second=None, *, arbitrary=False):
    """Opposite leaves x, X. Optional reverse degrees at Y,v are first, second.

    With arbitrary=True, h marks a nonempty intersection, with its size unused.
    """
    r = None if first is None else first - 1 - int(h == 0)
    t = None if second is None else second - 1 - int(h == 0)
    K = [
        ("x", 1),
        ("v", 1),
        ("a", r),
        ("b", None if r is None else 8 - r),
        ("X", 1),
        ("Y", 1),
        ("A", t),
        ("B", None if t is None else 8 - t),
        ("z", None),
        ("l", None if arbitrary else 3 - h),
        ("r", None if arbitrary else 3 - h),
        ("k", None if arbitrary and h else h),
    ]
    K = [(x, i) for x, i in K if i != 0]
    T = [x for x, i in K]
    N = [i for x, i in K]
    j = T.index("X")
    classes = [range(j), range(j, T.index("z")), range(T.index("z"), len(T))]

    def edge(i, j):
        i, j = sorted((i, j))
        if any(i in J and j in J for J in classes):
            return 0
        c, d = T[i], T[j]
        if d in "XYAB":
            if c == "x":
                return int(d == "Y")
            if d == "X":
                return int(c == "v")
            if c == "v" and d == "Y":
                return int(h == 0)
            if c == "v":
                return int(d == "A")
            if d == "Y":
                return int(c == "a")
            return None
        if c == "x":
            return int(d in "zr")
        if c == "X":
            return int(d in "zl")
        if c == "v":
            return int(d in "rk")
        if c == "Y":
            return int(d in "lk")
        if c == "a" and d in "lk":
            return 0
        if c == "A" and d in "rk":
            return 0
        return None

    s = proj(classes, N, edge, (10, 10, None))
    for i in (0, j):
        s.pos.append(1000 * s.var("p", i) - 27 * s.one)
    return s


def costs():
    s = leaf()
    s.pos.append(9000 * (s.var("p", 0) + s.var("p", 3)) - 1086 * s.one)
    yield "leaf", s
    for a, b, h in [(0, 0, 3), (0, 1, 2), (0, 2, 1), (1, 1, 1), (1, 2, 0)]:
        s = small((None,) * 4, (None, a, b, h))
        s.pos.append(9000 * total(s.var("p", i) for i in [0, 5, 6]) - 1912 * s.one)
        yield f"two-{a}{b}{h}", s


def cases():
    yield from costs()
    yield "both-3", coupled(3)
    for h in range(3):
        for i in range(2, 6):
            if h == 1 and i == 3:
                for j in range(3, 6):
                    yield f"both-1-3-{j}", coupled(1, 3, j)
            else:
                yield f"both-{h}-{i}", coupled(h, i)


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
    print(count, "verified tests for the two tens combined")


if __name__ == "__main__":
    run("--generate" in sys.argv)
