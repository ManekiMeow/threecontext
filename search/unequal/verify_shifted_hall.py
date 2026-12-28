"""Exact verifier for strict expansion between arbitrary positive contexts.

Run with ordinary CPython. Only integer arithmetic and the adjacent JSON
file are needed. All four matrices are assembled from the Gram identities
in the proof. The optional generator is not used.
"""

import json
from fractions import Fraction
from pathlib import Path


def check(ok, *info):
    if not ok:
        raise ValueError(info)


def leading_minors(matrix):
    """Fraction-free elimination without row exchanges."""
    prev = 1
    n = len(matrix)
    check(matrix == list(map(list, zip(*matrix))), "asymmetric")
    for k in range(n):
        pivot = matrix[k][k]
        check(pivot > 0, "nonpositive minor", k + 1, pivot)
        yield pivot
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                x = pivot * matrix[i][j] - matrix[i][k] * matrix[k][j]
                matrix[i][j], rem = divmod(x, prev)
                check(rem == 0, "inexact elimination", i, j)
        prev = pivot


def verify(record):
    m, contacts, scale = (record[k] for k in ("m", "contacts", "scale"))
    weights = record["coef"]
    check(type(scale) is int and scale > 0, "scale")
    check(all(type(x) is int for x in weights), "multipliers")
    count = 2 ** m
    rows = range(count)
    columns = range(count, count + m)
    size = 1 + 3 * (count + m)
    matrix = [[0] * size for _ in range(size)]
    weight = iter(weights)

    def update(u, v, k):
        # Trace then contributes twice the bracket, including on the diagonal.
        matrix[u][v] += k
        matrix[v][u] += k

    def zero(u, v, a=None, b=None):
        k = next(weight)
        update(u, v, k)
        if a is not None:
            update(a, b, -k)

    f, p, t = (list(range(i, size, 3)) for i in (1, 2, 3))

    # W = 8[PR,QR] - (8-m)|R|^2, R = psi - sum of displayed rows.
    # Both P and Q fix psi. Their images of row i are p[i] and t[i].
    update(0, 0, scale * (8 - (8 - m)))
    for i in rows:
        update(f[i], f[i], scale * (-16 + (8 - m)))
        for j in rows:
            update(p[i], t[j], scale * 8)

    # Homogeneous relations valid on the real part of any Hermitian Gram.
    for i in range(count + m):
        for v in (f, p, t):
            zero(0, v[i], f[i], f[i])
        zero(p[i], t[i])
        for j in range(count + m):
            zero(f[i], p[j], p[i], p[j])
            if (i in rows) == (j in rows):
                zero(f[i], t[j], t[i], t[j])
                if i < j:
                    zero(f[i], f[j])
            else:
                zero(f[i], t[j], f[i], f[j])

    # The first 2^m - 1 rows are the nonempty contact masks (including
    # empty groups as zero vectors). The last row is the extra contact z.
    for i in rows:
        extra = i == count - 1
        if not extra:
            k = next(weight)
            update(f[i], f[i], k)
            for j in columns:
                update(f[i], f[j], -k)
        for h, j in enumerate(columns):
            if extra:
                if h < contacts:
                    zero(p[i], p[j])
                elif contacts == 1:
                    zero(f[i], f[j])
            elif (i + 1) & (1 << h):
                zero(p[i], p[j])
            else:
                zero(f[i], f[j])
    check(next(weight, None) is None, "unused multiplier")
    minors = list(leading_minors(matrix))
    print("m", m, "contacts", contacts, "positive minors", len(minors),
          "determinant", minors[-1])


def middle():
    # Bound from (1) with a tangent at b, returned as constant + c*d + e*u.
    def plane(m, a, b):
        k = min((m - (1 + a) * j) ** 2 / (m * j) for j in range(1, m + 1))
        return 9 * a * a + b * b / 9, 2 * a - 2 - k - 2 * b / 9, m + 1 - 6 * a - 2 * b / 9

    check(plane(5, Fraction(1), Fraction(0))[1] == -Fraction(1, 15), "five")
    x, y, z = plane(4, Fraction(3, 4), Fraction(27, 4))
    a, b, c = plane(6, Fraction(4, 3), Fraction(45, 4))
    # Substitute d' = 9-u and u' = 9-d.
    lhs = (2 * x + a + 9 * (b + c), 2 * y - c, 2 * z - b)
    check(lhs == (Fraction(29, 16), -Fraction(9, 16), -Fraction(1, 9)), "four-six")
    check(lhs[0] + 3 * sum(lhs[1:]) == -Fraction(5, 24), "contradiction")
    for k in (7, 8):
        check((4 * k) % (k + 3) != 0, "integer contact degree")
    print("Middle sizes and disconnected case passed.")


if __name__ == "__main__":
    middle()
    data = json.loads(Path(__file__).with_name("shifted_hall.json").read_text())
    check(sorted((d["m"], d["contacts"]) for d in data) ==
          [(2, 1), (2, 2), (3, 1), (3, 2)], "incomplete cases")
    for item in data:
        verify(item)
