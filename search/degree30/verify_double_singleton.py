"""One event cannot see a single neighbour on each side."""

import gzip
from itertools import combinations
import json
from pathlib import Path

from model import System, total
from verify import verify
from verify_seven_leaf import Local


class Fixed(Local):
    """Use all individual Gram blocks, with no relabelling or containment test."""

    swap = ()
    all_blocks = True
    containment = False

    def build(s):
        N = len(s.contexts)
        s.base = [()] + [(i,) for i in range(N)]
        s.base.extend((i, -1 - c) for i in range(N) for c in range(3) if s.contexts[i] != c)
        for i, j in sorted(s.edges):
            s.base.extend([(i, j), (j, i)])
        s.g = s.gram(None, ())
        for c in range(3):
            s.extend(c)

    def patterns(s, c):
        rows = [i for i in range(len(s.contexts)) if c != s.contexts[i] and (i, c) not in s.closed]
        for j in range(len(rows) + 1):
            for p in combinations(rows, j):
                if not any(e in s.edges for e in combinations(p, 2)):
                    yield p


class Double(Fixed):
    # Fixed x,b,a followed by S and T. Contexts are C,A,B.
    mass_caps = {0: (9, 25)}
    closed = {(0, 2), (0, 1), (1, 0), (2, 0)}

    def __init__(s, n, m):
        System.__init__(s)
        S = tuple(range(3, 3 + n))
        T = tuple(range(3 + n, 3 + n + m))
        s.fixed = ((0,) + S + T, (2,), (1,))
        s.contexts = (0, 2, 1) + (0,) * (n + m)
        s.edges = {(0, 1), (0, 2)} | {(1, j) for j in S} | {(2, j) for j in T}
        s.build()
        for i, c in [(1, 1), (2, 2)]:
            s.pos.append(total(s.var(c, p, (), ()) for p in s.patterns(c) if i in p) - 3 * s.one)
        s.eq = [f for f in s.eq if any(f.values())]


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name("double_singleton.json.gz"), "rt") as stream:
        data = json.load(stream)
    for n, m in [(1, 1), (1, 2), (2, 2)]:
        print(n, m)
        verify(Double(n, m), data[f"{n}{m}"])
