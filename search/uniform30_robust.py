"""Arithmetic for the explicit near-uniform exclusion in (10,10,10).

Use rephased unit event vectors and Psi = sqrt(10) psi.
The squared norms are affine in the thirty scaled probabilities.
This checks the coefficients and error bounds without enumerating graphs.
"""
from fractions import Fraction as F


DELTA = F(1, 10000)
ROW = 1000
SIDE = 125
ERROR = (3 * ROW + 20 * SIDE) * DELTA

W = (9, 8, 8)
M = ((30, 5, 5), (5, 25, 0), (5, 0, 25))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def pair_coefficients(w, i, j, b, c):
    """Return coefficients of (1, d_B(i), d_B(j), d_C(i), d_C(j), m, n).

    Weights are -w, -i, -j on Psi and the chosen A rows. Each of b,c lists
    weights for events adjacent to i only, j only, and both, in that order.
    """
    for k in (0, 1, 2):
        for l in (0, 1, 2):
            if (k + 1) & (l + 1) == 0:
                assert dot(b[k], c[l]) == 0
    for row, u, v in zip((i, j), b[:2], c[:2]):
        coeff = dot(row, row) + 2 * dot(w, row) - 2 * (dot(row, u) + dot(row, v))
        assert abs(coeff) <= ROW
    for v in b + c:
        assert abs(dot(v, v) - 2 * dot(w, v)) <= SIDE
    constant = 10 * dot(w, w) + sum(dot(t, t) + 2 * dot(w, t) for t in (i, j))
    degrees, slopes = [], []
    for side in (b, c):
        for row, single in zip((i, j), side[:2]):
            value = dot(row, single)
            assert value == dot(row, side[2])
            constant -= 2 * value
        left, right, shared = [dot(v, v) - 2 * dot(w, v) for v in side]
        degrees += [left, right]
        slopes.append(shared - left - right)
    return (constant, *degrees, *slopes)


def check_pairs():
    same = pair_coefficients(
        (5, 0), (10, 6), (10, -6),
        ((6, 5), (6, -5), (9, 0)),
        ((6, F(36, 5)), (6, -F(36, 5)), (F(258, 25), 0)))
    opposite = pair_coefficients(
        (2, 3), (6, 2), (2, 9),
        ((5, 0), (0, 6), (F(81, 25), F(132, 25))),
        ((7, 0), (0, 7), (F(126, 25), F(147, 25))))
    high = pair_coefficients(
        (4, 2), (8, 1), (1, 6),
        ((F(13, 2), 0), (0, 5), (6, 4)),
        ((6, 0), (0, 4), (F(264, 47), F(144, 47))))
    assert same == (-F(254, 5), 1, 1, F(696, 25), F(696, 25), -11, -F(32736, 625))
    assert opposite == (-25, 5, 0, 21, 7, -F(1408, 125), -F(2933, 125))
    assert high == (94, -F(39, 4), 5, -12, 0, -F(29, 4), -F(9396, 2209))
    # Coefficient signs give the worst endpoints in the four ranges.
    for coeff, degrees, m, n, upper in (
            (same, (4, 4, 3, 3), 2, 2, -F(1572, 625)),
            (opposite, (4, 3, 3, 4), 2, 3, -F(173, 25)),
            (opposite, (4, 3, 2, 4), 2, 2, -F(557, 125)),
            (high, (4, 3, 4, 4), 2, 2, -F(4449, 4418))):
        assert dot(coeff, (1, *degrees, m, n)) == upper < -ERROR
        print(f"Two-row squared norm upper bound {upper}")


def group(a, b, d, e):
    """d B-neighbours of i and e of each partner j,k (analogous for C)."""
    # On a neighbour of i meeting t of j,k, use weight x in coordinate i
    # and y in each of the t coordinates. Else use b on all incident rows.
    def cost(t):
        x = F(30 * a - 5 * b * t, 30 - t)
        y = b - x / 5
        assert 30 * x + 5 * t * y == 30 * a
        assert 5 * x + 25 * y == 25 * b
        coeff = x * x - 18 * x + t * (y * y - 16 * y)
        assert abs(coeff) <= SIDE
        assert abs(t * (b*b - 16*b)) <= SIDE
        return coeff

    # Among the d neighbours, the counts by t=0,1,2 are
    # d-4+p, 4-2p, p for p common to i,j,k. Each of j,k has e-2
    # neighbours outside N(i). The inner products with the three M rows
    # are constant along each row's support, and row sums are one.
    constant = ((d - 4) * cost(0) + 4 * cost(1)
                + 2 * (e - 2) * (b*b - 16*b)
                - 2 * (30*a + 2*25*b))
    slope = cost(0) - 2 * cost(1) + cost(2)
    return constant, slope


def check_three():
    for i, row in enumerate(M):
        coeff = dot(row, row) + 2 * dot(W, row) - 2 * row[i] * (44 if i == 0 else 36)
        assert abs(coeff) <= ROW
    base = 10 * dot(W, W) + sum(dot(row, row) + 2*dot(W, row) for row in M)
    b0, b1 = group(21, 19, 4, 3)
    c0, c1 = group(23, 17, 3, 4)
    constant = base + b0 + c0
    assert b1 > 0 and c1 > 0
    maximum = constant + 2 * b1 + 2 * c1
    assert maximum == -F(45, 49) < -ERROR
    print(f"Squared norm {constant} + {b1} p + {c1} r <= {maximum}")


def check_rounding():
    d = DELTA
    lo, hi = 1-d, 1+d
    assert ERROR == F('0.55')
    assert lo / (1 + 9*d) * F(31, 30) > 1
    assert lo / (10*d) > 1
    for i in range(1, 10):
        for j in range(i, 10-i):
            k = 10-i-j
            assert (sorted([i, j, k]) in ([2, 4, 4], [3, 3, 4])
                    or F(1, i) + F(1, j) + F(1, k) >= F(31, 30))

    boundary = F('0.016')
    for count, a, b, c in ((2, F(3, 4), F(1, 2), F(1, 4)),
                           (4, F(3, 4), F(3, 4), F(1, 2))):
        assert a + b - c == 1
        left = (a*a - 2*a*c)*count
        right = (b*b - 2*b*c)*4
        assert left + right + 10*c*c == 1
        assert (abs(left) + abs(right) + 1)*d < boundary**2
    assert hi < F('1.001')**2
    assert F(9, 16)*8*hi < F('2.13')**2
    assert boundary * (F('1.001') + F('2.13')) + 2*d < F(1, 16)

    gap = F('0.0053')
    assert 5*d/18 < gap**2
    assert 12*gap < 1
    flat, weighted = F('0.0107'), F('0.011')
    assert 2*gap + d/3 < flat
    assert hi*flat + d/3 < weighted
    assert 2*(F(1, 3) + weighted) < lo
    assert 4*(F(1, 3) - weighted) > hi
    assert boundary * F('1.001') + F('3.5')*weighted + d/4 < F(1, 12)
    assert lo/2 - boundary * F('1.001') > F('0.48')
    assert F(1, 3) - weighted > F('0.32')
    assert F('0.48') + 2*F('0.32') > hi
    assert (F('0.48')**2 + 2*F('0.32')**2)/hi > F('0.43')
    assert hi - lo**2 * 4/(10-4*lo) < F('0.34')

    assert all(4 - 2*s + s*(s-1)//2 >= 1 for s in range(1, 11))
    assert gap + d/6 < F('0.006')
    assert 2*flat/3 + flat**2 < F('0.008')
    assert F(1, 9) + F('0.008') < F('0.12') < F(1, 6) - F('0.006')
    assert 2*(F(1, 9) - F('0.008')) > F('0.20') > F(1, 6) + F('0.006')
    print(f"Rounding and counting bounds verified at relative radius {d}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    check_rounding()
    check_pairs()
    check_three()
