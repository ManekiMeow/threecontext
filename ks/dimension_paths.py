"""Integer trace inequalities for the index-four patterns.

Verification uses only the standard library. The SDP search works with
Fourier blocks, but the saved tests are vectors on the original Gram
matrices. No trig functions or PSD tolerance enter this check.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, combinations
from pathlib import Path
import lzma
import sys
from multiplier_cycles import Pattern
from multiplier_catalog import graph

ZERO, ONE, DELTA = range(3)


def add(row, c, entry):
    for k, v in entry.items():
        row[k] += c * v


class Block:
    """Gram matrix with n cycles of length h and an optional fixed vector.

    rows[i][j][t] is the entry at (i,0),(j,t) for i>=j. With an
    extra vector, fixed is its diagonal followed by its n overlaps.
    """

    def __init__(self, name, cycles, entry, fixed=False):
        self.name = name
        self.n = len(cycles)
        self.h = len(cycles[0])
        assert all(len(c) == self.h for c in cycles)
        if fixed:
            self.fixed = [entry(None, None)] + [entry(None, c[0]) for c in cycles]
        else:
            self.fixed = []
        self.rows = [
            [[entry(c[0], x) for x in b] for b in cycles[: i + 1]] for i, c in enumerate(cycles)
        ]

    @classmethod
    def dense(cls, name, rows):
        return cls(name, [[i] for i in range(len(rows))], lambda i, j: rows[i][j])

    def apply(self, target, tests):
        n, h = self.n, self.h
        assert all(len(v) == n * h + int(bool(self.fixed)) for v in tests)
        tests = [v for v in tests if any(v)]
        if not tests:
            return
        if self.fixed:
            add(target, sum(v[0] ** 2 for v in tests), self.fixed[0])
            for i, x in enumerate(self.fixed[1:]):
                add(target, 2 * sum(v[0] * sum(v[i * h + 1 : i * h + h + 1]) for v in tests), x)
            tests = [v[1:] for v in tests]
        for i, line in enumerate(self.rows):
            for j, seq in enumerate(line):
                if h == 1:
                    add(target, (1 if i == j else 2) * sum(v[i] * v[j] for v in tests), seq[0])
                    continue
                for t, x in enumerate(seq):
                    if x:
                        value = sum(
                            a * v[j * h + (s + t) % h]
                            for v in tests
                            for s, a in enumerate(v[i * h : i * h + h])
                        )
                        add(target, (1 if i == j else 2) * value, x)


class Model:
    """Affine case. Use h times the tr/r moments, with D/r=p(1+delta)."""

    def __init__(self, name):
        self.g = g = Pattern(graph(name))
        self.p = g.p
        self.h = g.h
        self.acts = sorted(set(s for s, a in g.actions))
        self.starts = [i for i in g.parts if min(s[i] for s in self.acts) == i]
        self.name = name
        g.keys = self.keys = {"zero": ZERO, "one": ONE, "delta": DELTA}
        subgroup = {a for s, a in g.actions if s == tuple(g.parts)}
        for t in sorted(subgroup):
            cyc = [pow(t, k, g.p) for k in range(g.h)]
            if set(cyc) == subgroup:
                self.scales = cyc
                break
        else:
            raise ValueError("cyclic subgroup required")
        left = set(range(1, g.p))
        self.reps = []
        while left:
            a = min(left)
            self.reps.append(a)
            left -= {a * b % g.p for b in cyc}

    def N(self, x):
        return tuple(y for j in self.g.parts if j != x[0] for y in self.g.neighbours(x, j))

    def index(self, *word):
        """Delete identities and cyclic adjacent repeats before averaging."""
        v = []
        for t in word:
            if t is not None and (not v or v[-1] != t):
                v.append(t)
        if len(v) > 1 and v[0] == v[-1]:
            v.pop()
        if not v:
            raise ValueError()
        if len(v) == 1:
            return 1
        return self.g.index(tuple(v))

    def contrib(self, row, w, *letters):
        idx = self.index(*letters)
        if idx:
            row[idx] += w * (self.h if idx == 1 else 1)

    def orbits(self, L, rotate):
        if not rotate:
            return [[v] for v in L]
        C = []
        left = set(L)
        while left:
            i, t = min(left)
            v = [(i, t * a % self.p) for a in self.scales]
            assert len(set(v)) == self.h and set(v) <= left
            C.append(v)
            left -= set(v)
        return C

    def pure(self, x, z):
        """Keep middle projections allowed by both endpoints."""
        assert x[1] == 0
        g = self.g
        L = [v for v in self.N(x) if g.edge(v, z)]
        if not L:
            return

        def entry(v, w):
            row = Counter()
            self.contrib(row, 1, x, v, z, w)
            return row

        return Block(("pair", x, z), self.orbits(L, z[1] == 0), entry, x == z or g.edge(x, z))

    def mixed(self, x, j):
        """The second endpoint is the unused subspace of part j."""
        g = self.g
        L = [v for v in self.N(x) if v[0] != j]
        S = {v: set(g.neighbours(v, j)) for v in L}
        if x[0] != j:
            S[None] = set(g.neighbours(x, j))

        def entry(v, w):
            row = Counter()
            self.contrib(row, 1, x, v, w)
            for z in sorted(S[v] & S[w]):
                self.contrib(row, -1, x, v, z, w)
            return row

        return Block(("mixed", x, j), self.orbits(L, True), entry, x[0] != j)

    def residual(self, i, j):
        """Use I and whole-part sums between two unused projections.

        Average by translation to fix a coordinate of the first middle
        projection and by multiplication to group the second into orbits.
        The block has an overall factor 1/p, including the I entry.
        """
        g = self.g
        # averaged inner product on W = identity and whole part sum (1/p normalisation)
        row = Counter({1: -self.h if i != j else 0, 2: self.h})
        x = i, 0
        if i != j:
            for z in g.neighbours(x, j):
                self.contrib(row, 1, x, z)
        M = [[row]]
        L = [(k, 0) for k in g.parts if k not in (i, j)]
        offsets = [(0, 1)] + [(s, self.h) for s in self.reps]
        for k, v in enumerate(L):
            line = []
            row = Counter()
            self.contrib(row, 1, v)
            A = g.neighbours(v, i)
            B = g.neighbours(v, j)
            for a in A:
                self.contrib(row, -1, v, a)
            for b in B:
                self.contrib(row, -1, v, b)
            for a in A:
                for b in B:
                    if a == b or g.edge(a, b):
                        self.contrib(row, 1, v, a, b)
            line.append(row)
            for l, _ in L[: k + 1]:
                row = Counter()
                for z, m in offsets:
                    w = l, z
                    X = [a for a in A if g.edge(a, w)]
                    Y = [b for b in B if g.edge(b, w)]
                    self.contrib(row, m, v, w)
                    for a in X:
                        self.contrib(row, -m, v, a, w)
                    for b in Y:
                        self.contrib(row, -m, v, b, w)
                    for a in X:
                        for b in Y:
                            self.contrib(row, m, v, a, w, b)
                line.append(row)
            M.append(line)
        return M

    def build(self):
        g = self.g
        for i, j in combinations_with_replacement(g.parts, 2):
            if (i, j) == min(tuple(sorted((s[i], s[j]))) for s in self.acts):
                yield Block.dense(("sums", i, j), self.residual(i, j))
        for x, z in g.endpoints():
            M = self.pure(x, z)
            if M:
                yield M
        for i in self.starts:
            x = i, 0
            for a in self.reps:
                M = self.pure(x, (i, a))
                if M:
                    yield M
            for j in g.parts:
                if min(s[j] for s in self.acts if s[i] == i) == j:
                    yield self.mixed(x, j)
            yield self.pure(x, x)
        for w, k in sorted((w, k) for w, k in g.keys.items() if k > 2):
            if k > 2 and (len(w) == 2 or (len(w) == 4 and (w[0] == w[2] or w[1] == w[3]))):
                yield Block.dense(("nonnegative", w), [[Counter({k: 1})]])


class Explicit:
    """Uncompressed model on any finite allowed-overlap graph.

    allowed[v] gives the possible nonorthogonal neighbours of v.
    cliques is a nonempty collection of prescribed orthogonal sets.
    Supply mutually comparable labels. Use order=3 for at most one
    nonidentity endpoint or order=4 for both endpoints.
    """

    def __init__(self, allowed, cliques, order=4):
        assert order in (3, 4)
        V = sorted(allowed)
        label = {v: i for i, v in enumerate(V)}
        self.adj = [{label[u] for u in allowed[v]} for v in V]
        assert all(i not in a and all(i in self.adj[j] for j in a) for i, a in enumerate(self.adj))
        self.cliques = [tuple(sorted(label[v] for v in c)) for c in cliques]
        for C in self.cliques:
            assert C and len(set(C)) == len(C)
            assert all(y not in self.adj[x] for x, y in combinations(C, 2))
        self.p = max(map(len, self.cliques))
        self.keys = {}
        self.order = order

    def term(self, row, factor, *word):
        v = []
        for t in word:
            if t is not None and (not v or v[-1] != t):
                v.append(t)
        if len(v) > 1 and v[0] == v[-1]:
            v.pop()
        if not v:
            row[ONE] += factor * self.p
            row[DELTA] += factor * self.p
        elif len(v) == 1:
            row[ONE] += factor
        elif all(x in self.adj[y] for x, y in zip(v, v[1:] + v[:1])):
            w = min(tuple(s[i:] + s[:i]) for s in (v, v[::-1]) for i in range(len(s)))
            row[self.keys.setdefault(w, 3 + len(self.keys))] += factor

    def build(self):
        V = set(range(len(self.adj)))
        # Each endpoint has a polynomial expansion, a set of possible
        # middle vertices and a name. None denotes the identity.
        sides = [([(None, 1)], V, ("I",))]
        for v in sorted(V):
            sides.append(([(v, 1)], self.adj[v], ("P", v)))
        for C in self.cliques:
            sides.append(([(None, 1)] + [(v, -1) for v in C], V - set(C), ("R", C)))
        for (left, A, Q), (right, B, R) in combinations_with_replacement(sides, 2):
            if self.order == 3 and Q != ("I",):
                continue

            def entry(v, w):
                row = Counter()
                for x, a in left:
                    for z, b in right:
                        self.term(row, a * b, x, v, z, w)
                return row

            middle = [None] + sorted(A & B)
            yield Block((Q, R), [[v] for v in middle], entry)
        for w, k in self.keys.items():
            if len(w) == 2 or (len(w) == 4 and (w[0] == w[2] or w[1] == w[3])):
                yield Block.dense(("nonnegative", w), [[Counter({k: 1})]])


def check(blocks, tests, p):
    """An integer sum of squares plus absolute residual bounds."""
    assert all(type(j) is int and all(type(a) is int for a in v) for j, v in tests)
    q = Counter()
    for i, block in enumerate(blocks):
        block.apply(q, [v for j, v in tests if i == j])
    assert all(0 <= j < len(blocks) for j, v in tests)
    assert q[DELTA] > 0
    error = sum(abs(z) for i, z in q.items() if i > DELTA)
    return p * (1 + Fraction(-q[ONE] - error, q[DELTA]))


# Each lower bound below is rounded down to hundredths of D/r.
FLOORS = {
    "p97": 11238,
    "p137": 15252,
    "p157": 17537,
    "p173": 19178,
    "p193a": 21491,
    "p193b": 21676,
    "p281": 32507,
    "p337": 38999,
    "p353": 41051,
    "p457": 48213,
}


def save(path, tests):
    with lzma.open(path, "xt") as f:
        for i, v in tests:
            print(i, *v, file=f)


def read(path):
    tests = []
    with lzma.open(path, "rt") as f:
        for line in f:
            i, *v = map(int, line.split())
            tests.append((i, v))
    return tests


def verify(name, path):
    o = Model(name)
    tests = read(path)
    bound = check(list(o.build()), tests, o.p)
    print(
        name,
        len(tests),
        "squares, D/r >=",
        bound,
        "so D >=",
        -(-bound // 1),
        "for rays",
        flush=True,
    )
    return bound


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    root = Path(__file__).with_name("pathdata")
    for name in sys.argv[1:] or FLOORS:
        assert verify(name, root / f"{name}.txt.xz") * 100 >= FLOORS[name]
