"""Generate ordered two-root records directly from ten-point Venn diagrams."""

from collections import defaultdict
from functools import lru_cache
from itertools import product

N = 10
STRICT = frozenset(range(2, 9))


def venn():
    # left only, right only, shared. The complement fills the context.
    for a in range(N + 1):
        for b in range(N + 1 - a):
            for m in range(N + 1 - a - b):
                yield a, b, m


def sizes(part):
    a, b, m = part
    return (a + m, b + m)


def dual(record):
    c, e, n = record
    out = [(b, a, m) for a, b, m in n]
    if c[1]:
        out[0], out[1] = out[1], out[0]
    return c, e, tuple(out)


def orbit(record):
    c, e, (x, y, z) = record
    choices = (record,) if c[1] else (record, (c, e, (x, z, y)))
    return min(*choices, *map(dual, choices))


def required(*sizes):
    """Return all tight expansion sizes, or None if weak Hall fails."""
    if any(n > room for n, room in sizes):
        return None
    return frozenset(n for n, room in sizes if n == room)


def opposite(a, b):
    # No edges between the two lists of a root.
    return ((a, N - b), (b, N - a))


def local(x):
    return min(x) > 0 and max(x) < N and max(x) > 1


@lru_cache(None)
def diagrams():
    table = {}
    zero = (0, 0, 0)
    # Both roots lie in context 0. Completeness, private neighbours
    # and a strict path force precisely these two private-cell patterns.
    for y, z in product(venn(), repeat=2):
        if (bool(y[0]), bool(y[1])) != (bool(z[1]), bool(z[0])):
            continue
        if not (y[0] or y[1]):
            continue
        d, h = zip(sizes(y), sizes(z))
        if not (local(d) and local(h)) or min(d) == min(h) == 1:
            continue
        use = [*opposite(*d), *opposite(*h)]
        for a, b in [(y, z), (z, y)]:
            use.append((2, sum(a)))
            use.extend(opposite(sum(a), b[2]))
        ex = required(*use)
        if ex is not None:
            table[(0, 0), (), (zero, y, z)] = (d, h, ex)
    # Cross-context pair. x, y count private contacts excluding the roots.
    for x, y, z in product(range(N), range(N), venn()):
        a, b = sizes(z)
        adj = int(z[2] == 0)
        d, h = (y + adj, a), (x + adj, b)
        if not (local(d) and local(h)):
            continue
        if adj and (not x and not y or (not x or not y) and sum(z) != N):
            continue
        use = [*opposite(*d), *opposite(*h)]
        if not adj:
            use.extend(opposite(z[2], x))
            use.extend(opposite(z[2], y))
        ex = required(*use)
        if ex is not None:
            edge = ((0, 1),) if adj else ()
            table[(0, 1), edge, ((0, x, 0), (y, 0, 0), z)] = (d, h, ex)
    return table


def admitted(strict=STRICT, leaf=True):
    return {
        k for k, (d, h, ex) in diagrams().items() if not (strict & ex) and (leaf or 1 not in d + h)
    }


def two_forced_leaves(k):
    """Two distinct leaves in one context. See MIDDLE.md for the two proofs."""
    if k[0][1] == 0:
        return False
    d, h, _ = diagrams()[k]
    if k[1]:
        return d == h == (9, 1)
    return (d == (1, 9) and min(h) == 1) or (h == (1, 9) and min(d) == 1)


def counts():
    for omit in [STRICT, {3, 7}, {4, 5, 6}, set(range(3, 8)), set()]:
        shapes = admitted(STRICT - omit)
        print(
            "Omitting", sorted(omit), "ordered", len(shapes), "orbits", len(set(map(orbit, shapes)))
        )
    print("No leaves", len(set(map(orbit, admitted(leaf=False)))))


def compare(s):
    """Use only the variable-name interface of the pinned encoder."""
    groups = defaultdict(set)
    observed = {}
    for key, p in s.pairs.items():
        (r,) = p.r
        assert p.r[r] == 1
        groups[r].add(key)
        observed[key] = r
    target = diagrams()
    assert observed.keys() == target.keys(), (
        len(observed),
        len(target),
        min(observed.keys() ^ target.keys()),
    )
    lookup = {}
    for key, r in observed.items():
        assert lookup.setdefault(orbit(key), r) == r
        d, h, _ = target[key]
        p = s.pairs[key]
        assert (p.degree(), p.degree(1)) == (d, h)
    assert len(lookup) == len(groups)
    for key, index in s.ids.items():
        if isinstance(key[0], tuple):
            assert key[0] in observed
            if key[1] == "r":
                assert observed[key[0]] == index
    for leaf in [False, True]:
        ok = admitted(leaf=leaf)
        ids = {observed[t] for t in ok}
        assert set().union(*(groups[i] for i in ids)) == ok
        assert len(ids) == (3234 if leaf else 1646)
    return observed


if __name__ == "__main__":
    counts()
