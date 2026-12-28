"""An eleven has at most four units of degree above six towards two tens."""

import gzip
import json
import sys
from pathlib import Path

from mixed_high_leaf import check
from unequal import Form, System, total

FILE = Path(__file__).with_suffix(".json.gz")


def marked(ab, ac, bc, closed_b, closed_c, row_target, counts=(), *, sizes=(11, 10, 10)):
    """Each adjacency is 0 for absent, 1 for complete, None for optional.

    A mark in A with target h has its whole list on side h displayed.
    Each member of that list is itself closed into the other side.
    counts, when present, specify groups covering the entire eleven.
    """
    a, b, c = len(ab), len(bc), len(ac[0])
    assert sorted(sizes) == [10, 10, 11]
    ranges = [range(a), range(a, a + b), range(a + b, a + b + c)]
    A = ranges[0]
    d = [0] * a + [1] * b + [2] * c
    R = range(len(d))
    s = System()
    n = list(counts or [1] * a) + [1] * (b + c)

    def p(i):
        return s.var("p", i)

    def edge(i, j):
        i, j = sorted((i, j))
        if d[i] == d[j]:
            return 0
        if d[i] == 0:
            return ab[i][j - a] if d[j] == 1 else ac[i][j - a - b]
        return bc[i - a][j - a - b]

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
        i, h = x
        j, l = y
        if h == l:
            if d[i] == h or d[j] == h:
                return bare(i, j)
            if edge(i, j) == 1:
                return Form()
        elif d[i] == h:
            return gram((i, l), y)
        elif d[j] == l:
            return gram(x, (j, h))
        elif i == j and n[i] == 1:
            return Form()
        return s.var("G", *sorted((x, y)))

    L = [None] + [(i, h) for i in R for h in range(3)]
    s.blocks.append([[gram(x, y) for x in L] for y in L])
    for i in R:
        s.pos.append(n[i] * s.one - 9 * p(i))
        if sizes[d[i]] == 10:
            s.pos.append(1000 * p(i) - 27 * s.one)
    closed = {(a + j, 2) for j in closed_b} | {(a + b + j, 1) for j in closed_c}
    for i, h in enumerate(row_target):
        l = 3 - h
        assert any(edge(i, j) == 1 for j in ranges[h]) and all(
            edge(i, j) == 0 or (j, l) in closed for j in ranges[h]
        )
        closed.add((i, h))
        # P_h f_i misses every event outside the displayed opposite set.
        s.eq.append(p(i) - total(gram((i, h), (j, l)) for j in ranges[l]))
    for i, h in sorted(closed):
        s.eq.append(p(i) - total(bare(i, j) for j in ranges[h]))
        for j in R:
            if j < i and (j, h) in closed:
                continue
            if j == i or d[j] == h or edge(i, j) == 1:
                continue
            if all(edge(i, k) == 0 or edge(j, k) == 0 for k in ranges[h]):
                s.eq.append(gram((i, h), (j, h)))
    # Apply Cauchy to the undisplayed events on each side.
    for i, j in enumerate(ranges):
        h, l = [z for z in range(3) if z != i]
        if not i and counts:
            for x in L:
                s.eq.append(gram(x, None) - total(gram(x, (u, 0)) for u in A))
            for mask in range(1, 1 << a):
                H = [r for r in A if mask >> r & 1]
                z = sum(n[r] for r in H)
                if z > 1:
                    val = total(gram((v, 1), (w, 2)) for v in H for w in H)
                    s.pos.append((z - 1) * total(p(v) for v in H) - 8 * val)
            continue
        mass = total(p(z) for z in j)
        M = total(gram((z, h), (w, l)) for z in j for w in j)
        s.pos.append((sizes[i] - len(j)) * s.one - 9 * (s.one - mass))
        s.pos.append((sizes[i] - len(j) - 9) * (s.one - mass) + 8 * mass - 8 * M)
    return s, total(p(i) for i in A[:2])


def pair(k, light=None):
    """Opposite directions 9 and 8, distinct columns b and w.

    After x,y, group A by missing or seeing b. k rows see b.
    Columns of B are b,w. Those of T are q,c,d.
    """
    counts = [1, 1]
    ab = [[0, 1], [0, 1]]
    ac = [[1, 0, 0], [1, 0, 0]]
    bc = [[1, None, None], [0, 1, 1]]
    for m, z in enumerate([9 - k, k]):
        if not z:
            continue
        for num in [1, z - 1] if light == m and z > 1 else [z]:
            counts.append(num)
            ab.append([m, None])
            ac.append([1 - m, None, None])
    s, x = marked(ab, ac, bc, [1], [0], [2, 1], counts)
    if light is not None:
        assert k == 4
        s.pos.append(9 * s.one - 100 * s.var("p", 2 + light))
    s.pos.append(1000 * x - 27 * s.one)
    return s


def render(roots, left, right, third=False, *, sizes=(11, 10, 10)):
    """Encode two high events by their short lists (1=B, 2=T).

    left and right give the full B to T and T to B lists of their
    short-list members. An optional third A event has no fixed contacts.
    """
    b = 1 + max(left.keys() | set().union(*right.values()))
    c = 1 + max(right.keys() | set().union(*left.values()))
    ab = []
    ac = []
    for h, Y in roots:
        if h == 1:
            ab.append([int(i in Y) for i in range(b)])
            ac.append([int(all(j not in left[i] for i in Y)) for j in range(c)])
        if h == 2:
            ac.append([int(j in Y) for j in range(c)])
            ab.append([int(all(i not in right[j] for j in Y)) for i in range(b)])
    bc = []
    for i in range(b):
        row = []
        for j in range(c):
            value = None
            if i in left:
                value = int(j in left[i])
            if j in right:
                assert value in (None, int(i in right[j]))
                value = int(i in right[j])
            if any(ab[k][i] and ac[k][j] for k, h in enumerate(roots)):
                assert value != 1
                value = 0
            row.append(value)
        bc.append(row)
    if third:
        ab.append([None] * b)
        ac.append([None] * c)
    s, x = marked(ab, ac, bc, list(left), list(right), [h for h, _ in roots], sizes=sizes)
    if third:
        z = s.var("p", 2)
        s.pos.append(59 * s.one - 2000 * z)
        s.pos.append(9 * (x + z) - s.one)
    return s, x


def cases():
    s, x = render([(2, {0}), (1, {0})], {0: {0, 1}}, {0: {0}})
    s.pos.append(1000 * x - 27 * s.one)
    yield "98-overlap", s
    for k in range(1, 10):
        s = pair(k)
        if k == 4:
            s.pos[-1] = 20000 * (s.var("p", 0) + s.var("p", 1)) - 553 * s.one
            for i in [0, 1]:
                yield f"98-light-{i}", pair(k, i)
        yield f"98-{k}", s
    from mixed_high import marked as single

    s, x, _ = single(3, (3, 7))
    s.pos.append(1000 * x - 47 * s.one)
    yield "7-nested", s
    z = (2, {0, 1})
    base = {0: {0, 1}, 1: {0, 2}}
    other = {0: {0}, 1: {0, 1, 2}}
    for j, d in [(0, base), (1, other)]:
        for i in [1, 3]:
            q = {k for k in d if i in d[k]}
            s, x = render([z, (1, {i})], {i: q or {2}}, d)
            s.pos.append(144 * x - 7 * s.one)
            yield f"97-{j}-{i}", s
    s, x = render([z, (2, {0})], {}, other)
    s.pos.append(1000 * x - 59 * s.one)
    yield "97-share", s
    for i in [0, 1, 3]:
        q = {k for k in base if i in base[k]}
        s, x = render([z, (1, {i})], {i: q | set(range(2, 4 - len(q)))}, base, True)
        yield f"87-{i}", s
    s, x = render([z, (2, {0})], {}, base, True)
    yield "87-share", s


def generate():
    from generate import round_dual, solve

    certs = {}
    for name, s in cases():
        for refine in (False, True):
            try:
                cert = round_dual(s, solve(s, refine=refine))
                check(s, cert)
                certs[name] = cert
                break
            except ValueError:
                continue
        else:
            raise ValueError(name)
    blob = json.dumps(certs, separators=(",", ":")).encode()
    FILE.write_bytes(gzip.compress(blob, mtime=0))


def verify():
    with gzip.open(FILE) as f:
        certs = json.load(f)
    count = len(certs)
    for name, s in cases():
        check(s, certs.pop(name))
    if certs:
        raise ValueError("extra certificates")
    print(count, "verified high-degree inequalities")


def apply(s):
    """Two linear counts on an eleven opposite two tens."""
    for o, v in s.views.items():
        if o == (11, 10, 10):
            for h, budget in [(6, 4), (7, 2)]:
                used = total(max(0, max(p.degree()) - h) * p.r for p in v.rows(0))
                s.pos.append(budget * s.one - 11 * used)


if __name__ == "__main__":
    if "--generate" in sys.argv:
        generate()
    verify()
