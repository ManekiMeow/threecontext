"""Independent, standard-library checks of the local exclusions and caps.

Usage: python -S audit_inputs.py /path/to/threecontext
Reads source data with git show at the pinned revisions. Imports no repository code.
"""

import ast
from fractions import Fraction as Q
import itertools
import json
from pathlib import Path
import subprocess
import sys

ELEMENTARY = "fead2246ba3df19a50d32b49069a981c6b6677e8"
HALL = "7f81bfb6664f49e3a8019bb6df8c50380dfc871d"


def read(commit, filename):
    return subprocess.check_output(
        ["git", "-C", str(REPO), "show", commit + ":" + filename], text=True
    )


def check(test, detail):
    if not test:
        raise ValueError(detail)


def positive(matrix):
    """LDL* by the recurrence for its entries. Check the actual factorization."""
    n = len(matrix)
    check(n and all(len(row) == n for row in matrix), "invalid order")
    low = [[Q(0)] * n for _ in range(n)]
    diag, minors = [], []
    det = Q(1)
    for i, row in enumerate(matrix):
        for j in range(i + 1):
            partial = sum(low[i][k] * low[j][k] * diag[k] for k in range(j))
            if i == j:
                pivot = row[i] - partial
                check(pivot > 0, ("nonpositive pivot", i, pivot))
                low[i][i] = Q(1)
                diag.append(pivot)
                det *= pivot
                minors.append(det)
            else:
                low[i][j] = Q(row[j] - partial) / diag[j]
    for i, row in enumerate(matrix):
        for j, x in enumerate(row):
            check(
                x == sum(low[i][k] * low[j][k] * diag[k] for k in range(n)),
                ("LDL reconstruction", i, j),
            )
    return minors


class Form(dict):
    """Sparse formal vector, or linear combination of free symmetric Gram entries."""

    def __add__(self, other):
        out = Form(self)
        for key, x in other.items():
            val = out.get(key, 0) + x
            if val:
                out[key] = val
            elif key in out:
                del out[key]
        return out

    def __sub__(self, other):
        return self + (-1) * other

    def __rmul__(self, scalar):
        return Form({key: scalar * x for key, x in self.items() if scalar * x})


def atom(name):
    return Form({name: Q(1)})


def dot(v, w):
    out = Form()
    for i, x in v.items():
        for j, y in w.items():
            out += (x * y) * atom(tuple(sorted((i, j))))
    return out


def square(v):
    return dot(v, v)


def trace(matrix, vectors):
    check(len(matrix) == len(vectors), "Gram order")
    return sum(
        (
            c * dot(vectors[i], vectors[j])
            for i, row in enumerate(matrix)
            for j, c in enumerate(row)
        ),
        Form(),
    )


class Relations:
    """Echelon reduction in the free Gram variables."""

    def __init__(self):
        self.basis = {}

    def reduce(self, row):
        for key, eq in self.basis.items():
            if key in row:
                row = row - row[key] * eq
        return row

    def add(self, eq):
        row = self.reduce(eq)
        if row:
            key = min(row)
            self.basis[key] = (Q(1) / row[key]) * row

    def identity(self, eq):
        residual = self.reduce(eq)
        check(not residual, ("nonzero coefficient", residual))

    def projector(self, pairs):
        """For known pairs (u,Pu), impose Pu orthogonal to v-Pv."""
        for _, pu in pairs:
            for v, pv in pairs:
                self.add(dot(pu, v - pv))


S = atom("psi")
H = square(S)


def ordered_path():
    file = "search/minimality_work/round6/d19/cert_path.json"
    multipliers = [Q(x) for x in json.loads(read(ELEMENTARY, file))]
    check(len(multipliers) == 18 and multipliers[-1] == -6, "path multipliers")
    # Rebuild the old certificate from its list of Gram-entry equalities.
    eqs = [
        "01 11",
        "02 22",
        "12",
        "03 11",
        "04 11",
        "05 22",
        "06 22",
        "13 33",
        "14 44",
        "25 55",
        "26 66",
        "15 23",
        "35 23",
        "16 24",
        "46 24",
        "34",
        "56",
        "36",
    ]
    mat = [[Q(0)] * 7 for _ in range(7)]
    mat[0][0], mat[1][1], mat[2][2] = Q(8, 45), Q(-1), Q(-1)
    for coeff, eq in zip(multipliers, eqs):
        for sign, ij in zip((-1, 1), eq.split()):
            i, j = map(int, ij)
            mat[i][j] += sign * coeff / 2
            mat[j][i] += sign * coeff / 2
    minors = positive(mat)
    s, x, y, qx, rx, qy, ry = vectors = [S] + [atom(c) for c in "xyabcd"]
    rel = Relations()
    rel.projector([(s, s), (x, qx), (y, qy)])
    rel.projector([(s, s), (x, rx), (y, ry)])
    for z, qz, rz in [(x, qx, rx), (y, qy, ry)]:
        rel.add(dot(s - z, z))
        rel.add(dot(qz, rz))
    rel.add(dot(x, y))
    p = square(x) + square(y)
    t = dot(qx, ry)
    rel.identity(trace(mat, vectors) - Q(8, 45) * H + p - 6 * t)
    # Independent two-square identity, including the version t != 0.
    u = [x, 2 * qx - x, 2 * rx - x]
    v = [y, 2 * ry - y, 2 * qy - y]
    b, a = (847, 1017, 765), (539, 369, 765)
    plus = sum((k * (l + r) for k, l, r in zip(b, u, v)), Form())
    minus = sum((k * (l - r) for k, l, r in zip(a, u, v)), Form())
    rel.identity(dot(S, plus) - 2629 * p)
    rel.identity(square(plus) + square(minus) - 1228250 * p - 7185024 * t)
    alpha, beta = Q(1228250, 2629**2), Q(7185024, 2629**2)
    bound = (6 * alpha + beta) ** 2 / (24 * beta)
    check(alpha < bound < Q(8, 45), "strict path bounds")
    print(
        "Ordered path: original LDL,", len(minors), "pivots. Two-square bounds", alpha, "and", bound
    )


def block(rows, cols, required, missing):
    """Start with independent vectors for all local events and projection images."""
    vertices = rows + cols
    f, p, t = [{i: atom(prefix + str(i)) for i in vertices} for prefix in "fpt"]
    rel = Relations()
    for group in (rows, cols):
        for i, j in itertools.combinations(group, 2):
            rel.add(dot(f[i], f[j]))
        rel.projector([(S, S)] + [(f[i], f[i] if i in group else t[i]) for i in vertices])
    rel.projector([(S, S)] + [(f[i], p[i]) for i in vertices])
    for i in vertices:
        rel.add(dot(f[i], S - f[i]))
        rel.add(dot(p[i], t[i]))
    for i, j in required:
        rel.add(dot(p[i], p[j]))
    for i, j in missing:
        rel.add(dot(f[i], f[j]))
    return rel, f, p, t


def two():
    note = read(HALL, "exclusions/33-two-hall.md")
    matrix = [list(map(int, row.split())) for row in note.split("```")[1].strip().splitlines()]
    source = ast.parse(read(HALL, "search/degree30/verify_two_hall.py"))
    (stored,) = [
        x.value for x in source.body if isinstance(x, ast.Assign) and x.targets[0].id == "M"
    ]
    check(matrix == list(map(list, ast.literal_eval(stored))), "two matrix variants")
    minors = positive(matrix)
    check(
        minors
        == [
            465,
            1521021,
            415350958,
            13317849774,
            48703981982,
            231805836711,
            706150766212,
            997674676656,
            1647406022208,
        ],
        "two leading minors",
    )
    rel, f, p, t = block([0, 1], [2, 3], [(0, 3), (1, 2), (1, 3)], [(0, 2)])
    x, y, b, e = (f[i] for i in range(4))
    X, Y = x + y, b + e
    for z in (x, y):
        rel.add(dot(z, S - Y))
    c = dot(p[0] + p[1], p[2] + p[3])
    target = 120 * square(X) + 8 * square(Y) - 32 * c - 15 * H
    W = 3 * S - 2 * (p[0] + p[1] + t[0] + t[1]) + X
    J = Q(1, 4) * (11 * S - 2 * Y)
    rel.identity(16 * (8 * square(S - X) - 2 * dot(W, J) + square(J)) - target)
    vectors = [S, x, y, b, e, p[2], p[3], t[2], t[3]]
    test = trace(matrix, vectors) + 31 * target
    rel.identity(test)
    # Negative control. Omit the edge y-e, while retaining both confinement equations.
    weak, *_ = block([0, 1], [2, 3], [(0, 3), (1, 2)], [(0, 2)])
    for z in (x, y):
        weak.add(dot(z, S - Y))
    check(weak.reduce(test) == 9088 * dot(p[1], p[3]), "two edge sensitivity")
    print("Two rows: both coefficient identities,", len(minors), "pivots, det", minors[-1])


def three():
    data = json.loads(read(HALL, "search/degree30/three_hall.json"))
    expected = [
        (314, [-3480, -3322, -3322], 153917574921773255487664718491801024),
        (58, [-596, -596, -612], 21684496765272350977178653410891),
    ]
    check(len(data) == 2, "expected both three-row certificates")
    rows, cols = [0, 1, 2, 6], [3, 4, 5]
    for n, (scale, weights, lower) in enumerate(data):
        check((scale, weights) == expected[n][:2], "three multipliers")
        check([len(row) for row in lower] == list(range(1, 23)), "three shape")
        check(
            all(type(x) is int for x in [scale] + weights + sum(lower, [])),
            "noninteger certificate",
        )
        matrix = [row + [tail[i] for tail in lower[i + 1 :]] for i, row in enumerate(lower)]
        minors = positive(matrix)
        check(minors[-1] == expected[n][2], "three determinant")
        required = [(i, j) for i in rows[:3] for j in cols if j != i + 3] + [(6, 3)]
        missing = [(i, i + 3) for i in rows[:3]]
        if n == 0:
            missing += [(6, 4), (6, 5)]
        else:
            required += [(6, 4)]  # neither hypothesis at (6,5)
        rel, f, p, t = block(rows, cols, required, missing)
        vectors = [S] + [d[i] for i in range(7) for d in (f, p, t)]
        Y = sum((f[j] for j in cols), Form())
        lhs = trace(matrix, vectors)
        for i, weight in enumerate(weights):
            lhs += weight * dot(f[i], S - Y)
        R, PR, BR = [S - sum((d[i] for i in rows), Form()) for d in (f, p, t)]
        rhs = scale * (8 * dot(PR, BR) - 5 * square(R))
        rel.identity(lhs - rhs)
        # Negative control. Omit the last required contact of the fourth row.
        weak, *_ = block(rows, cols, required[:-1], missing)
        leftover = (2466, 596)[n] * dot(p[6], p[3 + n])
        check(weak.reduce(lhs - rhs) == leftover, "three contact sensitivity")
        print(
            "Three rows, case",
            n + 1,
            ": coefficient identity,",
            len(minors),
            "pivots, det",
            minors[-1],
        )


def charge(m, a):
    """All allowed integer degree penalties in the local Hall inequality."""
    return [(m - (1 + a) * k) ** 2 / (m * k) for k in range(1, m + 1)]


def hall_arithmetic():
    # Coefficients in units 9p. Complementary parameters are d'=9-u, u'=9-d.
    d, u, one = atom("d"), atom("u"), atom("one")

    def tangent(m, a, b, complement=False):
        k = min(charge(m, a))
        x, y = (9 * one - u, 9 * one - d) if complement else (d, u)
        return (
            (9 * a**2 + b**2 / 9) * one
            + (2 * a - 2 - k - 2 * b / 9) * x
            + (m + 1 - 6 * a - 2 * b / 9) * y
        )

    check(min(charge(5, Q(1))) == Q(1, 15), "5")
    four = tangent(4, Q(3, 4), Q(27, 4))
    six = tangent(6, Q(4, 3), Q(45, 4), True)
    check(2 * four + six == Q(29, 16) * one - Q(9, 16) * d - Q(1, 9) * u, "4,6")
    check(
        sum(v * (1 if k == "one" else 3) for k, v in (2 * four + six).items()) == Q(-5, 24),
        "4,6 sign",
    )
    seven = tangent(7, Q(3, 2), Q(27, 2), True)
    check(seven == 4 * d + 2 * u - Q(27, 2) * one - Q(1, 84) * (9 * one - u), "7")
    check((Q(27, 2) + Q(6, 84)) / 2 == Q(95, 14), "7 implies contact bound")
    charges = charge(3, Q(3, 4))
    check(charges == [Q(25, 48), Q(1, 24), Q(9, 16)], "3")
    check(Q(81, 16) - Q(9, 4) - Q(9, 4) == Q(9, 16) == sum(charges[:2]), "singleton contradiction")
    # Enumerate ordered incidence triples surviving pair expansion and no twins.
    rows = [set(i for i in range(3) if n >> i & 1) for n in range(1, 8)]
    patterns = set()
    for triple in itertools.combinations(rows, 3):
        if all(len(i | j) == 3 for i, j in itertools.combinations(triple, 2)):
            patterns.add(tuple(sorted(map(len, triple))))
    check(patterns == {(1, 2, 3), (2, 2, 3), (2, 2, 2)}, patterns)
    # Compute the full-row case in fresh Gram variables and then perform elimination.
    rel, f, p, t = block([0, 1, 2], [3, 4, 5], [(0, j) for j in [3, 4, 5]], [])
    X, Y, PX, PY = [
        sum(subset, Form())
        for subset in (
            [f[i] for i in range(3)],
            [f[i] for i in range(3, 6)],
            [p[i] for i in range(3)],
            [p[i] for i in range(3, 6)],
        )
    ]
    for i in range(3):
        rel.add(dot(f[i], S - Y))
    Z = [2 * (p[i] + t[i]) - f[i] - Q(2, 9) * S - Q(5, 18) * X for i in range(3, 6)]
    rel.identity(dot(sum(Z, Form()), f[0]) + Q(1, 2) * square(f[0]))
    rel.identity(
        3 * sum(map(square, Z), Form())
        - Q(4, 9) * H
        - Q(5, 36) * square(X)
        + square(Y)
        + Q(10, 3) * dot(PX, PY)
    )
    rel.identity(square(X + Q(1, 2) * f[0] - Y) - square(Y) + square(X) - Q(1, 4) * square(f[0]))
    r = atom("r")
    c4 = 2 * d + Q(1, 4) * r - Q(9, 4) * one
    upper = 4 * one + Q(5, 36) * d - u - Q(5, 6) * c4 - Q(1, 4) * r
    check(upper == Q(47, 8) * one - Q(55, 36) * d - u - Q(11, 24) * r, "full")
    check(Q(47, 8) + Q(11, 24) * Q(28, 15) - Q(95, 14) + Q(3, 72) == Q(-17, 1260), "full-row sign")
    check(3 * Q(9, 4) < Q(95, 14), "fourth row needed")
    print("Hall arithmetic: 4,6 give -5/24. Full row gives -17/1260. Patterns", sorted(patterns))


def caps():
    # The source syntax is matched structurally, and only the data table is evaluated.
    src = read(ELEMENTARY, "search/minimality_work/round10/elementary/elem.py")
    (function,) = [node for node in ast.parse(src).body if getattr(node, "name", "") == "cap"]
    table = ast.literal_eval(function.body[2].value)
    expected = ast.parse("""
a, b = sorted(d)
T = {}
if a == 1:
    return (80, 297) if b == 9 else (2, 5)
return T.get((a,b), (10,9))
""").body
    function.body[2].value = ast.Dict(keys=[], values=[])
    check(list(map(ast.dump, function.body[1:])) == list(map(ast.dump, expected)), "cap syntax")
    count, seen = 0, {}
    for a in range(1, 6):
        for b in range(a, 11 - a):
            ranges = [(Q(n - 1, 9), Q(n, 9)) for n in (a, b)]
            vals = []
            for x, y in itertools.product(*(ends + (None,) for ends in ranges)):
                v = (x, y, None)
                # With active values fixed, free positive entries coincide.
                w = (Q(1) - sum(z for z in v if z is not None)) / v.count(None)
                pt = [w if z is None else z for z in v]
                if min(pt) > 0 and all(l <= z <= h for z, (l, h) in zip(pt, ranges)):
                    vals.append(10 / sum(1 / z for z in pt))
            best = max(vals)
            if a == 1:
                check(min(best, Q(2, 5)) == (Q(80, 297) if b == 9 else Q(2, 5)), (a, b))
            elif best != Q(10, 9):
                seen[a, b] = best
            count += 1
    check(seen == {pair: Q(*bound) for pair, bound in table.items()}, "degree table")
    for num, slope, const, root in [
        (4, 9, 1, Q(1, 9)),
        (625, 495, 64, Q(4, 45)),
        (25, 0, 1, Q(1, 15)),
    ]:
        # (const - slope*y)(1-5y) - num*y(1-9y) = k (y-root)^2.
        k = 5 * slope + 9 * num
        check(
            k > 0 and k * root**2 == const and 2 * k * root == 5 * const + slope + num,
            ("leaf", root),
        )
    print(
        "Degree caps:",
        count,
        "unordered pairs, including (1,1) before its exclusion.",
        "Leaf tangencies and maximum checked.",
    )


def psd_rank(matrix):
    """Rational elimination, admitting dependent rows."""
    a = [list(map(Q, row)) for row in matrix]
    check(a == list(map(list, zip(*a))), "asymmetric Gram matrix")
    rank = 0
    while a:
        pivot, row = a[0][0], a[0][1:]
        check(pivot > 0 or (pivot == 0 and not any(row)), "invalid PSD pivot")
        a = [line[1:] for line in a[1:]]
        if pivot:
            rank += 1
            a = [
                [x - row[i] * row[j] / pivot for j, x in enumerate(line)]
                for i, line in enumerate(a)
            ]
    return rank


def negative_controls():
    """Size restrictions matter, even among honest positive realizations."""
    points = list(itertools.product(range(3), repeat=2))
    directions = [(1, 0), (0, 1), (1, 1), (1, 2)]
    lines = [
        {i for i, (x, y) in enumerate(points) if (a * x + b * y) % 3 == r}
        for a, b in directions
        for r in range(3)
    ]
    A, B, C = list(range(9)), list(range(9, 21)), list(range(21, 33))
    G = [[0] * 33 for _ in range(33)]  # 72 times the Gram matrix of f_i
    for i in A + B + C:
        G[i][i] = 8 if i in A else 6
    for j in B + C:
        for i in lines[(j - 9) % 12]:
            G[i][j] = G[j][i] = 2
    for j in B:
        for k in C:
            if lines[j - 9].isdisjoint(lines[k - 21]):
                G[j][k] = G[k][j] = 3

    def valid(groups, gram, rank):
        check(psd_rank(gram) == rank, "rank")
        for side in groups:
            check(sum(gram[i][i] for i in side) == 72, "state norm")
            for i, j in itertools.combinations(side, 2):
                check(gram[i][j] == 0, "context orthogonality")
            for i in range(len(gram)):
                check(sum(gram[i][j] for j in side) == gram[i][i] > 0, "state sum")
        for i, j, k in itertools.product(*groups):
            check(gram[i][j] * gram[j][k] * gram[k][i] == 0, "triangle")

    valid((A, B, C), G, 20)
    # Three parallel lines meet exactly three columns in the other line copy.
    check([k for k in C if any(G[j][k] for j in B[:3])] == C[:3], "tight 3 by 3")
    # Split the first point into two orthogonal positive labels using one new dimension.
    split = [row + [row[0] // 2] for row in G]
    for i in range(1, 33):
        split[i][0] = split[0][i] = G[i][0] // 2
    split[0][0], split[0][33] = 4, 0
    split.append(split[0][:])
    split[33][0], split[33][33] = 0, 4
    valid((A + [33], B, C), split, 21)
    check(all(split[0][j] == split[33][j] for j in B + C), "twins")
    # Neither a path of one order nor of the other is possible.
    check(not any(split[0][j] * split[j][k] * split[k][33] for j in B for k in C), "path")
    print("Size controls: H33 has a tight three-set, and its split (10,12,12) has twins.")


if __name__ == "__main__":
    REPO = Path(sys.argv[1]) if len(sys.argv) > 1 else Path.cwd()
    ordered_path()
    caps()
    hall_arithmetic()
    two()
    three()
    negative_controls()
