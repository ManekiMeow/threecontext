"""Small integer certificates for disjoint partner lists. Run with assertions."""

from itertools import product

CERT = [
    # k, rho, m, h, multipliers of the seventeen zero forms in the proof
    (
        1,
        13,
        24,
        141,
        [112, -89, -302, -33, -424, -221, 109, 189, -32, 220, -59, -122, -21, -44, 10, -77, 23],
    ),
    (
        2,
        9,
        70,
        92,
        [239, -111, -393, -104, -626, -477, 137, 373, -60, 233, -76, -119, -19, -61, 9, -85, 37],
    ),
    (
        3,
        7,
        34,
        17,
        [95, -31, -117, -53, -199, -191, 37, 139, -19, 57, -21, -29, -2, -18, 2, -21, 13],
    ),
    (
        4,
        6,
        60,
        15,
        [149, -36, -148, -98, -266, -303, 43, 205, -24, 59, -25, -31, 2, -22, 2, -22, 17],
    ),
    (5, 5, 29, 4, [64, -13, -54, -48, -97, -130, 14, 83, -8, 18, -9, -10, 2, -8, 1, -7, 7]),
]


def matrix(k, rho, m, h, mult):
    # Evaluate quadratic forms on the seven unit vectors and pairwise sums.
    def form(z):
        X, psi, S, Y, Z, U, L = z
        zeros = [
            *(w * (psi - w) for w in (X, S, Y, Z)),
            X * (Y - X),
            X * (Z - X),
            X * S,
            Y * Z,
            S * Z,
            (psi - X - S) * Y,
            (U - S) * psi,
            (U - S) * Y,
            (U - S) * U,
            (L - S) * psi,
            L * L - S * S,
            L * X,
            L * Z,
        ]
        assert len(mult) == len(zeros)
        return (
            m * (psi**2 - Y**2 - rho * X**2)
            + h * ((2 * U + L) ** 2 - k * S**2)
            + 2 * sum(a * b for a, b in zip(mult, zeros))
        )

    I = range(7)
    d = [form([int(j == i) for j in I]) for i in I]
    M = [[0] * 7 for _ in I]
    for i, j in product(I, repeat=2):
        a = form([(p == i) + (p == j) for p in I]) - d[i] - d[j]
        assert a % 2 == 0
        M[i][j] = a // 2
    return M


def verify(M):
    # Fraction-free symmetric elimination. Each pivot is a leading minor.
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
    for data in CERT:
        k, rho, m, h, _ = data
        assert m > 0 and h > 0
        print("k", k, "rho", rho, "det", verify(matrix(*data)))
