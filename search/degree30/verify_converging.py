"""Across the three contexts there is at most one singleton."""

import gzip
from itertools import permutations, product, combinations_with_replacement
import json
from pathlib import Path

from model import System, total
from verify import verify
from verify_double_singleton import Fixed
from verify_nested_seven import diag


class Same(Fixed):
    # x,b,y then S,T.
    mass_caps = {0: (9, 25), 2: (9, 25)}
    closed = {(0, 2), (2, 2), (1, 0), (1, 1)}

    def __init__(s):
        System.__init__(s)
        s.fixed = ((0, 3, 4), (2, 5, 6), (1,))
        s.contexts = (0, 2, 1, 0, 0, 1, 1)
        s.edges = {(0, 1)} | {(1, j) for j in range(2, 7)}
        s.build()
        s.eq = [f for f in s.eq if any(f.values())]

    def patterns(s, c):
        for p in super().patterns(c):
            if (c == 1 and 0 not in p) or (c == 0 and 2 not in p):
                continue
            yield p


class Conv(Fixed):
    # x,b,z,y then S,T. Edges between the first u and a rows are variable.
    mass_caps = {0: (9, 25), 3: (9, 25)}
    closed = {(0, 2), (3, 2), (1, 0), (2, 1)}

    def __init__(s, tag):
        System.__init__(s)
        n, u, v, a = map(int, tag[:4])
        S = tuple(range(4, 4 + n))
        T = tuple(range(4 + n, 4 + n + v))
        s.fixed = ((0,) + S, (3,) + T, (1, 2))
        s.contexts = (0, 2, 2, 1) + (0,) * n + (1,) * v
        s.edges = {(0, 1), (0, 3), (2, 3)} | {(1, j) for j in S} | {(2, j) for j in T}
        s.edges |= {(3 if j < 4 + u else 2, j) for j in S}
        s.edges |= {(0 if j < 4 + n + a else 1, j) for j in T}
        s.edges |= {
            (i, j) for bit, (i, j) in zip(tag[4:], product(S[:u], T[:a]), strict=True) if bit == "1"
        }
        s.build()
        s.eq = [f for f in s.eq if any(f.values())]

    def patterns(s, c):
        for p in super().patterns(c):
            if c == 0 and 2 not in p and 3 not in p:
                continue
            if c == 1 and 0 not in p and 1 not in p:
                continue
            yield p

    def counts(s, h, k):
        for c, i, n in [(1, 0, h), (0, 3, k)]:
            if not n:
                continue
            r = n - sum((min(i, j), max(i, j)) in s.edges for j in s.fixed[c])
            tab = [s.gram(c, p) for p in s.patterns(c) if i in p]
            s.eq.extend(total(v(a, b) for v in tab) - r * s.g(a, b) for a, b in diag(s.base))
        s.eq = [f for f in s.eq if any(f.values())]


def names():
    # Enumerate binary matrices up to independent row and column permutations.
    for (n, u), (v, a) in combinations_with_replacement(
        [(1, 0), (1, 1), (2, 0), (2, 1), (2, 2)], 2
    ):
        for bits in product("01", repeat=u * a):
            if (
                min(
                    tuple(bits[i * a + j] for i in pi for j in pj)
                    for pi in permutations(range(u))
                    for pj in permutations(range(a))
                )
                != bits
            ):
                continue
            yield f"{n}{u}{v}{a}" + "".join(bits)


class Last(Conv):
    projected_zeros = True

    def __init__(s, tag):
        super().__init__("22220110")
        s.counts(7, 7)

        def cnt(c, *indices):
            return total(s.var(c, p, (), ()) for p in s.patterns(c) if set(indices) <= set(p))

        for i in [4, 5, 6, 7]:
            c = 1 if i < 6 else 0
            a = cnt(c, i)
            b = cnt(2, i)
            s.pos.extend([b - 2 * s.one, 6 * s.one - a - b, 4 * s.one - a, 5 * s.one - b])
            for j in [4, 5, 6, 7]:
                if (i < 6) != (j < 6) or i == j:
                    continue
                s.pos.append(b - cnt(2, i, j) - s.one)
        for i, j in [(4, 6), (5, 7)]:
            s.pos.append(cnt(2, i, j) - s.one)

        def cut(c, indices, k):
            bank = [s.gram(c, p) for p in s.patterns(c) if set(indices) <= set(p)]
            s.eq.extend(total(g(a, b) for g in bank) - k * s.g(a, b) for a, b in diag(s.base))

        if tag == "both":
            for c, p in [(1, (0, 4, 5)), (0, (3, 6, 7))]:
                s.pos.append(s.gram(c, p)((), ()) - 18 * s.one)
        else:
            cut(1, (4, 5), int(tag))
            s.eq = [f for f in s.eq if any(f.values())]


def cases():
    yield "same", Same()
    for tag in names():
        if tag not in ("21211", "22220110"):
            yield tag, Conv(tag)
            continue
        for h in range(5, 8 if tag == "21211" else 7):
            s = Conv(tag)
            s.counts(h, 0)
            yield f"{tag}-{h}", s
    for extra in ("0", "1", "both"):
        yield "last-" + extra, Last(extra)


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name("converging.json.gz"), "rt") as source:
        data = json.load(source)
    for tag, s in cases():
        print(tag, flush=True)
        verify(s, data.pop(tag))
    if data:
        raise ValueError("unused certificates")
