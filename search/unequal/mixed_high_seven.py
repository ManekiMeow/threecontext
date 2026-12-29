"""At most three units of degree above five towards the other ten."""

import gzip
import json
import sys
from itertools import combinations, permutations, product
from pathlib import Path

from mixed_high_leaf import check
from mixed_high_six import model
from unequal import Bank, Form, total

FILE = Path(__file__).with_suffix(".json.gz")


def profiles():
    """Column counts for marked rows with degrees 7,6,6."""
    for i, j, k in product(range(3, 6), range(3, 6), range(2, 6)):
        if i > j:
            continue
        for h in range(5):
            n = [0, 7 - i - j + h, 6 - i - k + h, i - h, 6 - j - k + h, j - h, k - h, h]
            n[0] = 10 - sum(n)
            if min(n) >= 0:
                yield tuple(n)


def proj(masks, B, C, bc, limits):
    """Three-context Gram. A has three rows + unmarked, B,C as specified."""
    n = [1, 1, 1, 7] + list(B) + list(C)
    a = 4
    b = len(B)
    c = len(C)
    classes = [range(a), range(a, a + b), range(a + b, a + b + c)]
    d = [0] * a + [1] * b + [2] * c
    ids = range(len(d))
    cols = range(3)
    tags = [1, 2, 4, 0] + masks
    s = Bank((10, 10, 11))

    def edge(i, j):
        i, j = sorted((i, j))
        if d[i] == d[j]:
            return 0
        if d[i] == 0:
            return None if i == 3 else int(bool(tags[i] & tags[j]))
        return bc[i - a][j - a - b]

    def p(i):
        return s.var("p", i)

    def bare(i, j):
        if i == j:
            return p(i)
        if edge(i, j) == 0:
            return Form()
        return s.var("u", *sorted((i, j)))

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
        elif i == j and n[i] == 1:
            return Form()
        return s.var("g", *sorted((x, y)))

    v = [None] + [(i, h) for i in ids for h in cols]
    pivots = [max(J, key=lambda i: n[i]) for J in classes]
    W = [None] + [(i, h) for i in ids if i not in pivots for h in cols]
    s.blocks.append([[gram(x, y) for y in W] for x in W])
    for i in ids:
        h, k = [z for z in cols if z != d[i]]
        s.pos.append(n[i] * s.one - 9 * p(i))
        if n[i] > 1:
            s.pos.append((n[i] - 1) * p(i) - 8 * gram((i, h), (i, k)))
    for J in classes:
        for h in cols:
            for x in v:
                s.eq.append(gram(x, None) - total(gram(x, (u, h)) for u in J))
    for J, den, numer in limits:
        s.pos.append(numer * s.one - den * total(p(i) for i in J))
    s.dedup()
    return s


def local(B):
    absent = [i for i, n in enumerate(B) if not i & 1 for _ in range(n)]
    assert len(absent) == 3
    perms = [
        p
        for p in permutations(range(3))
        if all(absent[i] == absent[p[i]] for i in range(3))
    ]
    for r in [2, 3]:
        for w in combinations(range(1, 8), r):
            if any(not any(h >> j & 1 for h in w) for j in range(3)):
                continue
            if all(h.bit_count() == 1 for h in w):
                continue
            if any(
                tuple(sorted(sum(1 << p[j] for j in range(3) if h >> j & 1) for h in w))
                < w
                for p in perms
            ):
                continue
            yield absent, w


def short(B, absent, w, caps=None):
    """The target B has size 10 or 11, and the other target has the remaining size."""
    third = 21 - sum(B)
    H = len(w)
    Btags = absent + [i for i, b in enumerate(B) if i & 1 and b]
    Bn = [1] * 3 + [B[i] for i in Btags[3:]]
    q = []
    for h in w:
        avail = 0
        for i, j in enumerate(absent):
            if h >> i & 1:
                avail |= j
        q.append(7 ^ avail)
    n = [1] * H
    for hit in [0, 2, 4, 6]:
        max_count = min(
            [third - 4]
            + [third - 7 - sum(bool(m & i) for m in q[:H]) for i in [2, 4] if hit & i]
        )
        poss = [j for j in Btags if not j & hit]
        z = hit
        for j in poss:
            z |= j
        if z != 7:
            continue
        slots = sum(m for m, j in zip(Bn, Btags) if not j & hit)
        max_count = min(max_count, (1 << slots) - 1)
        if caps is not None:
            max_count = min(max_count, caps[hit // 2])
        if max_count:
            q.append(hit)
            n.append(max_count)
    bc = [
        [int(h >> i & 1) for h in w] + [0 if k & v else None for v in q[H:]]
        for i, k in enumerate(Btags)
    ]
    if caps is not None and 6 in q[H:]:
        # A mask-six member must meet the sole mask-one column.
        bc[Btags.index(1)][q.index(6, H)] = 1
    limits = []
    for a in [0, 1]:
        ns = Bn if not a else n
        if a == 0:
            groups = range(len(Btags))
        else:
            groups = range(len(q))
        for i in groups:
            possible = [
                j
                for j in (range(len(q)) if a == 0 else range(len(Btags)))
                if (bc[i][j] if a == 0 else bc[j][i]) != 0
            ]
            vals = [(n if a == 0 else Bn)[j] for j in possible]
            size = sum(vals)
            if size <= 2:
                mark = 4 + (0 if not a else len(Btags)) + i
                limits.append(
                    ([mark], 1000, ns[i] * (0 if not size else 40 if size == 1 else 95))
                )
    # Optional rows based on certified degree caps only
    for i, x in enumerate([68, 91, 91] if third == 11 else [63, 88, 88]):
        limits.append(([i], 1000, x))
    return proj(Btags + q, Bn, n, bc, limits)


def propose(s):
    from generate import round_dual, solve

    for refine in (False, True):
        try:
            cert = round_dual(s, solve(s, refine=refine))
            check(s, cert)
            return cert
        except ValueError:
            pass
    return None


def label(k):
    return "".join(map(str, k))


def tails(B, w):
    if label(B) not in {"01121212", "11020222"} or w != (3, 5, 6):
        raise ValueError("unapproved refinement")
    yield 4, 4, 4, 0
    for j in range(1, 2 + B[0]):
        for a, b in product(range(1, 5 - j), repeat=2):
            c = 8 - a - b - j
            if a <= b and c >= 3:
                yield c, a, b, j


def run(generate=False):
    if generate:
        data = {}
    else:
        with gzip.open(FILE) as f:
            data = json.load(f)
    counts = [0, 0, 0]

    def try_case(name, s, level):
        if generate:
            cert = propose(s)
            if cert is None:
                return False
            data[name] = cert
        elif name not in data:
            return False
        else:
            check(s, data.pop(name))
        counts[level] += 1
        return True

    for B in profiles():
        key = label(B)
        if try_case(key, model(B), 0):
            continue
        for absent, w in local(B):
            name = key + "-" + label(w)
            if try_case(name, short(B, absent, w), 1):
                continue
            for cap in tails(B, w):
                if not try_case(name + "-" + label(cap), short(B, absent, w, cap), 2):
                    raise ValueError("missing certificate")
    if generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
        )
    elif data:
        raise ValueError("unexpected certificate")
    print(counts, "verified seven-six-six tests")


if __name__ == "__main__":
    run("--generate" in sys.argv)
