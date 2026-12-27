"""Small exact certificates for the second neighbourhood of an event."""

from pathlib import Path
import json

# d neighbours in B, k possible partners in A.
# Last two parameters are lower bounds (hundredths) for non-neighbour
# mass / root probability on B or C, if nonzero.
CASES = (
    (4, 4, 0, 0),
    (5, 5, 0, 0),
    (6, 6, 0, 0),
    (7, 7, 0, 0),
    (2, 4, 815, 0),
    (3, 3, 730, 0),
    (3, 4, 655, 0),
    (4, 5, 570, 0),
    (4, 5, 0, 600),
)


def terms(q, case):
    d, k, r, s = case
    h, x, u, b, t, v, w, y, j, z = q[:10]
    R = h - x - u
    targets = [
        ((h, x, u, j), ((y, j),)),
        ((h, y, b, v), ((x, b), (u, v))),
        ((h, t, w, z), ((x, t), (u, w), (y, z))),
    ]
    eq = [(a - c) * m for block, pairs in targets for a, c in pairs for m in block]
    eq.extend(
        [
            x * (h - x),
            u * (h - u),
            y * (h - y),
            x * u,
            y * t,
            b * t,
            y * R,
            b * R,
            x * (h - y),
            b * (h - y),
        ]
    )
    if s:
        l = q[10]
        eq.extend([l * (h - l), l * y, l * b, (u - w) * l, (y - z) * l, x * (h - l), t * (h - l)])
    Vx, Vu, Vy = 2 * (b + t) - x, 2 * (v + w) - u, 2 * (j + z) - y
    costs = [
        Vu**2 - k * u**2,
        (3 * h - Vx - Vu) ** 2 - (9 - k) * R**2,
        Vy**2 - d * y**2,
        (3 * h - Vy) ** 2 - (10 - d) * (h - y) ** 2,
    ]
    if r:
        costs.append(100 * (h - y) ** 2 - r * x**2)
    if s:
        costs.append(100 * (h - l) ** 2 - s * x**2)
    return eq + costs


def matrix(case, coeff):
    n = 11 if case[3] else 10
    m = 4 + sum(int(r > 0) for r in case[2:])
    assert min(coeff[-m:]) >= 0 and all(type(a) is int for a in coeff)

    def form(q):
        return sum(a * b for a, b in zip(coeff, terms(q, case), strict=True))

    I = range(n)
    d = [form([int(i == p) for p in I]) for i in I]
    return [[form([(p == i) + (p == j) for p in I]) - d[i] - d[j] for j in I] for i in I]


def verify(M):
    prev = 1
    while M:
        a = M[0][0]
        assert a > 0
        rows = []
        for row in M[1:]:
            r = [a * v - row[0] * b for v, b in zip(row[1:], M[0][1:])]
            assert all(v % prev == 0 for v in r)
            rows.append([v // prev for v in r])
        prev, M = a, rows
    return prev


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("side_partners.json").read_text())
    for case, coeff in zip(CASES, data, strict=True):
        print(case, "det", verify(matrix(case, coeff)))
