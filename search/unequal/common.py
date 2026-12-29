"""An 8 by 8 and a 3 by 3 integer matrix for the common-neighbor bound."""

from fractions import Fraction as Q


M = [
    [2520, 591, -366, -1442, -3193, -3193, -1604, -1597],
    [591, 3301, -2473, -2416, -5278, -5291, 1031, 1009],
    [-366, -2473, 1856, 1778, 3884, 3894, -830, -812],
    [-1442, -2416, 1778, 2196, 4794, 4806, 0, 0],
    [-3193, -5278, 3884, 4794, 10558, 10568, 0, 54],
    [-3193, -5291, 3894, 4806, 10568, 10582, 0, 44],
    [-1604, 1031, -830, 0, 0, 0, 1660, 1624],
    [-1597, 1009, -812, 0, 54, 44, 1624, 1624],
]
N = [[368, -1419, -734], [-1419, 5474, 2830], [-734, 2830, 1466]]


def check(matrix):
    if matrix != list(map(list, zip(*matrix, strict=True))):
        raise ValueError("matrix not symmetric")
    pivots = []
    while matrix:
        pivot = matrix[0][0]
        if pivot <= 0:
            raise ValueError("bad pivot")
        pivots.append(pivot)
        matrix = [
            [x - p[0] * Q(y, pivot) for x, y in zip(p[1:], matrix[0][1:], strict=True)]
            for p in matrix[1:]
        ]
    return len(pivots)


def expansion(t, p, q, r, b, c, d, e, f, h, l, m, n, o, x, y):
    # G in the order psi,H,K,b,c,d,V,Z.  t is the state norm squared.
    G = [
        [t, p, q, p - r, h, p - h, q, q],
        [p, p, r, b, c, d, r, 0],
        [q, r, q, 0, 0, 0, e, f],
        [p - r, b, 0, b, x, 0, l, m],
        [h, c, 0, x, c, 0, n, 0],
        [p - h, d, 0, 0, 0, d, o, 0],
        [q, r, e, l, n, o, e, y],
        [q, 0, f, m, 0, 0, y, f],
    ]
    J = [[p, b, c], [b, b, -x], [c, -x, c]]

    def dot(A, B):
        return sum(x * y for a, b in zip(A, B, strict=True) for x, y in zip(a, b, strict=True))

    return dot(M, G) + dot(N, J) + 491 * (9 * p - t - 8 * x) + 406 * (13 * q - 5 * t - 8 * y)


if __name__ == "__main__":
    print("positive pivots", check(M), check(N))
    residual = [expansion(*(int(i == j) for j in range(16))) for i in range(16)]
    if residual != [-1] + [0] * 15:
        raise ValueError(residual)
    print("identity", residual)
    for k in (3, 4, 5, 7):
        r2 = Q((k - 1) * (9 - min(8, k + 2)), (10 - k) * min(8, k + 2))
        if not (r2 > Q(19, 40) ** 2 and r2 * (10 - k) / (Q(819, 100) - (k - 1)) > Q(1, 4)):
            raise ValueError("gap", k)
    print("verified analytic bounds for 3, 4, 5 and 7 rows")
