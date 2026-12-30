"""Integer fourth-moment certificates for the four-basis multiplier graphs.

Only standard Python is needed for verification. A vertex (i,x) belongs
to part i. The allowed neighbours in part j have offsets in S[i,j].
A word names the averaged, scaled real trace of a projector product.
"""

from collections import Counter
from itertools import combinations, permutations
from fractions import Fraction
from math import gcd
import sys

from multiplier_catalog import graph
from pathlib import Path


class Pattern:
    def __init__(self, data):
        if isinstance(data, Path):
            import json

            data = json.loads(data.read_text())
        self.p = p = data["p"]
        self.parts = range(4)
        self.S = {}
        for label, offsets in data["sets"].items():
            i, j = map(int, label)
            self.S[i, j] = set(offsets)
            self.S[j, i] = {-x % p for x in offsets}

        # Check the whole affine action against the input, without assuming
        # any particular primitive root convention in the data file.
        pairs = list(combinations(self.parts, 2))
        self.h = h = (p - 1) // data["e"]
        assert all(
            len(self.S[k]) % h == 0 and min(self.S[k]) > 0 and max(self.S[k]) < p for k in pairs
        )
        scales = {}
        for a in range(1, p):
            if gcd(a, p) == 1:
                scales[a] = {(i, j): {a * x % p for x in self.S[i, j]} for i, j in pairs}
        actions = [
            (s, a)
            for s in permutations(self.parts)
            for a, sets in scales.items()
            if all(sets[i, j] == self.S[s[i], s[j]] for i, j in pairs)
        ]
        identity = tuple(self.parts)
        group = [a for s, a in actions if s == identity]
        assert len(group) == h
        self.edge_orbits = {}
        for (i, j), offsets in self.S.items():
            left = set(offsets)
            self.edge_orbits[i, j] = reps = []
            while left:
                reps.append(min(left))
                orbit = {a * reps[-1] % p for a in group}
                assert len(orbit) == h and orbit <= left
                left -= orbit
        self.actions = actions

        # A first directed edge can be put in a unique normal form for
        # its endpoints. Retain all maps attaining that form, since the
        # unoccupied parts can sometimes still be permuted.
        self.maps = {}
        for (i, j), offsets in self.S.items():
            best = min((s[i], s[j]) for s, _ in actions)
            for t in offsets:
                target = min(t * a % p for s, a in actions if (s[i], s[j]) == best)
                self.maps[i, j, t] = [
                    (s, a) for s, a in actions if (s[i], s[j]) == best and t * a % p == target
                ]
                assert self.maps[i, j, t]
        self.keys = {"zero": 0, "one": 1}

    def neighbours(self, u, k):
        i, x = u
        return [(k, (x + a) % self.p) for a in sorted(self.S[i, k])]

    def edge(self, u, v):
        i, x = u
        j, y = v
        return i != j and (y - x) % self.p in self.S[i, j]

    def index(self, w):
        """Real traces are unchanged by rotation, reversal and averaging."""
        if any(not self.edge(u, v) for u, v in zip(w, w[1:] + w[:1])):
            return 0
        best = None
        for seq in (w, w[::-1]):
            for k in range(len(seq)):
                r = seq[k:] + seq[:k]
                (i, x), (j, y) = r[:2]
                for s, a in self.maps[i, j, (y - x) % self.p]:
                    key = tuple((s[b], (z - x) * a % self.p) for b, z in r)
                    if best is None or key < best:
                        best = key
        return self.keys.setdefault(best, len(self.keys))

    def endpoints(self):
        seen = set()
        for i, j in combinations(self.parts, 2):
            for t in range(self.p):
                if (i, j, t) in seen:
                    continue
                yield (i, 0), (j, t)
                for s, a in self.actions:
                    seen.add((s[i], s[j], a * t % self.p))
                    seen.add((s[j], s[i], -a * t % self.p))


def system(g):
    """Build the Gram blocks and the sparse zero relations on their entries."""
    blocks, relations = [], set()

    def equal(indices, rhs):
        terms = Counter(indices)
        terms[rhs] -= 1
        row = tuple(sorted((i, c) for i, c in terms.items() if i and c))
        if row:
            relations.add(row)

    for x, z in g.endpoints():
        # Gram of P_z P_y P_x for the two possible intermediate parts.
        parts = [i for i in g.parts if i not in (x[0], z[0])]
        paths = [[y for y in g.neighbours(x, i) if g.edge(y, z)] for i in parts]
        middle = paths[0] + paths[1]
        if not middle:
            continue
        block = [[g.index((x, y, z, w)) for w in middle] for y in middle]
        blocks.append(block)
        for y, row in zip(middle, block):
            rhs = g.index((x, y, z))
            equal(row[: len(paths[0])], rhs)
            equal(row[len(paths[0]) :], rhs)

    for (i, j), reps in sorted(g.edge_orbits.items()):
        x = (i, 0)
        if len(reps) > 1:
            equal([g.index((x, (j, t))) for t in reps], 1)
        for t in reps:
            y = (j, t)
            pair = g.index((x, y)) if len(reps) > 1 else 1
            for k in g.parts:
                if k in (i, j):
                    continue
                # Expand the trace of P_x P_y, or P_x P_y^2, through part k.
                equal([g.index((x, y, z)) for z in g.neighbours(y, k)], pair)
                equal([g.index((x, y, z, y)) for z in g.neighbours(y, k)], pair)

    # Two distinct orthogonal endpoints in the same part. Generate
    # these equations up to the multipliers preserving each part.
    group = [a for s, a in g.actions if s == tuple(g.parts)]
    for i in g.parts:
        seen = set()
        for t in range(1, g.p):
            if t in seen:
                continue
            seen.update(t * a % g.p for a in group)
            x, z = (i, 0), (i, t)
            for j in g.parts:
                if i == j:
                    continue
                for y in g.neighbours(x, j):
                    if not g.edge(y, z):
                        continue
                    for k in g.parts:
                        if k not in (i, j):
                            equal(
                                [g.index((x, y, z, w)) for w in g.neighbours(x, k) if g.edge(w, z)],
                                0,
                            )

    return blocks, sorted(relations)


def verify(name, multipliers, tests):
    g = Pattern(graph(name))
    blocks, relations = system(g)
    assert len(relations) == len(multipliers)
    coeff = Counter()
    for r, row in zip(multipliers, relations):
        for j, a in row:
            coeff[j] -= r * a
    for block, *row in tests:
        assert 0 <= block < len(blocks)
        matrix = blocks[block]
        assert len(row) == len(matrix)
        for i, (a, entries) in enumerate(zip(row, matrix)):
            coeff[entries[i]] += a * a
            for j in range(i):
                assert entries[j] == matrix[j][i]
                coeff[entries[j]] += 2 * a * row[j]

    # Moment 0 vanishes, moment 1 equals one. Every other moment is
    # bounded in modulus by one, including for incomplete parts.
    error = sum(abs(c) for i, c in coeff.items() if i > 1)
    margin = -coeff[1] - error
    assert margin > 0, (name, coeff[1], error)
    # If D/r = p + epsilon, one missing resolution contributes at
    # most h*epsilon/p, and a substituted pair at most epsilon/p.
    gap = Fraction(g.p * margin, (g.h + 1) * sum(map(abs, multipliers)))
    print(
        f"{name}: {len(blocks)} blocks, constant {coeff[1]}, "
        f"error {error}, D/r >= {g.p} + {gap}"
    )
    return gap


def read_tests(path):
    tests = {}
    for line in path.read_text().splitlines():
        if line.startswith(("p", "e")):
            name = line.strip()
            assert name not in tests
            tests[name] = []
        else:
            tests[name].append(list(map(int, line.split())))
    return tests


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    names = set(sys.argv[1:])
    tests = read_tests(Path(__file__).with_suffix(".txt"))
    assert names <= tests.keys()
    for name, (multipliers, *rows) in tests.items():
        if not names or name in names:
            verify(name, multipliers, rows)
