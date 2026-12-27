"""A maximum has a partner reached on both sides. Integer arithmetic only."""

from pathlib import Path
import json
from itertools import combinations

# A string fixes the contacts in Y, labelled 1,2,3. A star leaves all free.
PATTERNS = ("1 1 * *", "123 * * *", "12 12 * *", "12 23 * *", "12 1 2 3")


def terms(z, pattern):
    """Quadratic forms as scalar products, evaluated in one coordinate."""
    x, psi, b, t = z[:4]
    u, bu, cu = z[4:8], z[8:12], z[12:16]
    y, ay, cy = z[16:19], z[19:22], z[22:25]
    R, Y = psi - x - sum(u), sum(y)
    # Pairs (source, projection), and known vectors in the range.
    A = (zip(y, ay), [psi, x, *u, *ay])
    B = (zip([x, *u], [b, *bu]), [psi, b, *bu, *y])
    C = (zip([x, *u, *y], [t, *cu, *cy]), [psi, t, *cu, *cy])
    eq = [(p - q) * v for pairs, targets in (A, B, C) for p, q in pairs for v in targets]
    eq.extend(a * (psi - a) for a in (x, *u, *y))
    for group in ([x, *u], y):
        eq.extend(a * d for a, d in combinations(group, 2))
    eq.extend(a * t for a in (*u, *y))  # disjoint partners and triangle freedom
    eq.extend(a * R for a in (*y, b))
    eq.extend(a * (psi - Y) for a in (x, b))
    eq.extend(a * d for a, d in zip([b, *bu, *ay], [t, *cu, *cy]))
    for i, marks in enumerate(pattern.split()):
        if marks != "*":
            for j in range(3):
                eq.append(cu[i] * cy[j] if str(j + 1) in marks else u[i] * y[j])
    VR = 3 * psi + x + sum(u) - 2 * (b + t + sum(bu) + sum(cu))
    return eq + [(psi - Y) ** 2 - 7 * x * x, VR**2 - 5 * R**2]


def verify(data):
    for pattern in PATTERNS:
        coeff = data[pattern]
        assert all(type(u) is int for u in coeff) and min(coeff[-2:]) >= 0

        def form(z):
            return sum(a * b for a, b in zip(coeff, terms(z, pattern), strict=True))

        # Polarize, retaining the factor two.
        Q = range(25)
        d = [form([int(i == p) for p in Q]) for i in Q]
        M = [[form([(p == i) + (p == j) for p in Q]) - d[i] - d[j] for j in Q] for i in Q]
        prev = 1
        while M:
            a = M[0][0]
            assert a > 0
            rows = []
            for row in M[1:]:
                v = [a * v - row[0] * b for v, b in zip(row[1:], M[0][1:])]
                assert all(i % prev == 0 for i in v)
                rows.append([i // prev for i in v])
            prev, M = a, rows
        print(pattern, "positive definite")


if __name__ == "__main__":
    verify(json.loads(Path(__file__).with_name("max_partner.json").read_text()))
