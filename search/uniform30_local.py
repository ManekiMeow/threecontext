"""Rational arithmetic for the analytic proof in exclusions/15-uniform-exclusion.md.

No enumeration of supports or degree profiles. Run with Python 3.
"""
from fractions import Fraction as F


W = (9, 8, 8)
M = ((30, 5, 5), (5, 25, 0), (5, 0, 25))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def group(a, b, d, e):
    """d B-neighbours of i and e of each partner j,k (analogous for C)."""
    # On a neighbour of i meeting t of j,k, use weight x in coordinate i
    # and y in each of the t coordinates. Else use b on all incident rows.
    def cost(t):
        x = F(30 * a - 5 * b * t, 30 - t)
        y = b - x / 5
        assert 30 * x + 5 * t * y == 30 * a
        assert 5 * x + 25 * y == 25 * b
        return x * x - 18 * x + t * (y * y - 16 * y)

    # Among the d neighbours, the counts by t=0,1,2 are
    # d-4+p, 4-2p, p for p common to i,j,k. Each of j,k has e-2
    # neighbours outside N(i). The inner products with the three M rows
    # are constant along each row's support, and row sums are one.
    constant = ((d - 4) * cost(0) + 4 * cost(1)
                + 2 * (e - 2) * (b*b - 16*b)
                - 2 * (30*a + 2*25*b))
    slope = cost(0) - 2 * cost(1) + cost(2)
    return constant, slope


def check_three_rows():
    base = 10 * dot(W, W) + sum(dot(row, row) + 2*dot(W, row) for row in M)
    b0, b1 = group(21, 19, 4, 3)
    c0, c1 = group(23, 17, 3, 4)
    constant = base + b0 + c0
    assert (constant, b1, c1) == (-F(72409, 841), F(1117955, 41209), F(637143, 41209))
    maximum = constant + 2 * b1 + 2 * c1
    assert maximum == -F(45, 49)
    print(f"Squared norm {constant} + {b1} p + {c1} r <= {maximum}")


def check_two_rows():
    # Coordinates are x, y, U, V, D, D', F, F', R. Store the coefficients of
    # their Gram entries as arrays in the affine variables
    # 1, m, n, |D|, |D'|, |F|, |F'|, x.U, y.U, x.V, y.V, D.F', D'.F.
    # Here |D| denotes squared norm, all inner products use their real part.
    gram = [[[0] * 13 for _ in range(9)] for _ in range(9)]

    def set_entry(i, j, *terms):
        for index, coefficient in terms:
            gram[i][j][index] = coefficient
        gram[j][i] = gram[i][j]

    set_entry(0, 0, (0, 1))
    set_entry(1, 1, (0, 1))
    for j in range(2, 8):
        set_entry(j, j, (j-1, 1))
    set_entry(8, 8, (0, 10), (1, -1), (2, -1))
    for i in (0, 1):
        set_entry(i, 2, (7+i, 1))
        set_entry(i, 3, (9+i, 1))
        set_entry(i, 4+i, (0, 1), (7+i, -1))
        set_entry(i, 6+i, (0, 1), (9+i, -1))
        set_entry(i, 8, (0, 1), (7+i, -1), (9+i, -1))
    for j in range(4, 8):
        set_entry(8, j, (j-1, 1))
    set_entry(4, 7, (11, 1))
    set_entry(5, 6, (12, 1))
    u = (4, -4, 0, 0, -3, 3, -4, 4, 0)
    v = (100, 100, -46, -58, -60, -60, -60, -60, 50)
    coefficients = [
        sum((300*u[i]*u[j] + v[i]*v[j]) * gram[i][j][k]
            for i in range(9) for j in range(9)) for k in range(13)
    ]
    assert coefficients == [-7000, -384, 864, 300, 300, 2400, 2400] + [0]*6
    # Both slopes are negative after imposing d <= 8-2m and e <= 6-2n.
    const, cm, cn, cd, _, ce, _ = coefficients[:7]
    assert cm-2*cd < 0 and cn-2*ce < 0
    assert const + 2*(cm+cn) + 4*cd + 2*ce == -40
    print("Two-row squared-norm combination is at most -40")


def check_count():
    for d, e in [(2, 4), (3, 3), (3, 4), (4, 2), (4, 3), (4, 4)]:
        assert d*(d-1)//2 == 3 + 3*(d-3) + (d == 2)
        assert d*e == 9 + 3*(d+e-6) + (d == e == 4) - (min(d, e) == 2)
    for h in range(11):
        assert h*(h-1)//2 >= h-1
    assert all(5-2*s+s*(s-1)//2 >= 2 for s in range(1, 11))
    print("Degree and counting identities verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    check_two_rows()
    check_three_rows()
    check_count()
