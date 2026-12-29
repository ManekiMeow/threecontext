"""Check the two-row Hall obstruction by exact integer arithmetic."""

M = (
    (  465,   243,  -574,  1148,  1186, -2150, -2528,  -956, -1191),
    (  243,  3398,  2694,  -207,   304,   496,  -510, -2111, -4106),
    ( -574,  2694,  3722, -1750, -2444,  3143,  5040, -1397,  -703),
    ( 1148,  -207, -1750,  3668,  1961, -7249, -4669, -3656,  -532),
    ( 1186,   304, -2444,  1961,  4818, -3086, -9522,   541, -5298),
    (-2150,   496,  3143, -7249, -3086, 14498,  7755,  7752,     0),
    (-2528,  -510,  5040, -4669, -9522,  7755, 19044,     0, 10025),
    ( -956, -2111, -1397, -3656,   541,  7752,     0,  7312,    -9),
    (-1191, -4106,  -703,  -532, -5298,     0, 10025,    -9, 10596),
)


def leading_minors(matrix):
    """Yield leading determinants by fraction-free elimination."""
    rows = [list(row) for row in matrix]
    prev = 1
    while rows:
        pivot = rows[0][0]
        if pivot <= 0:
            raise ValueError(f"Nonpositive leading determinant {pivot}")
        yield pivot
        for row in rows[1:]:
            for j in range(1, len(row)):
                val = pivot * row[j] - row[0] * rows[0][j]
                row[j], rem = divmod(val, prev)
                if rem:
                    raise ArithmeticError("Inexact division")
        rows = [row[1:] for row in rows[1:]]
        prev = pivot


def verify_coefficient(h, tx, ty, tb, te, z, c, r, s, t, g, i, j, m, n):
    """Check both linear identities at one formal choice of Gram entries."""
    # Vectors in order: state, x, y, b, e, Pb, Pe, Π_C b, Π_C e.
    # h is the state norm squared (9). The four local masses are tx,ty,tb,te.
    # z denotes [y,b], and c denotes [x,Pb].
    # r,s,t and g,i,j give the two projected 2-by-2 Gram blocks.
    # m,n are the two free inner products between those blocks.
    gram = (
        (h, tx, ty, tb, te, tb, te, tb, te),
        (tx, tx, 0, 0, tx, c, 0, 0, tx),
        (ty, 0, ty, z, ty-z, 0, 0, z, ty-z),
        (tb, 0, z, tb, 0, r, s, g, i),
        (te, tx, ty-z, 0, te, s, t, i, j),
        (tb, c, 0, r, s, r, s, 0, m),
        (te, 0, 0, s, t, s, t, n, 0),
        (tb, 0, z, g, i, 0, n, g, i),
        (te, tx, ty-z, i, j, m, 0, i, j),
    )
    d, u = tx + ty, tb + te
    target = 120*d + 8*u - 32*c - 15*h
    # Sixteen times the square-completion expression.
    wy = 3*u - d - 2*c
    w_rest = 3*(h-u) - 2*d + 2*c
    square = 128*(h-d) - 8*(9*wy + 11*w_rest) + 81*u + 121*(h-u)
    trace = sum(M[k][l] * gram[l][k] for k in range(9) for l in range(9))
    if square != target or trace != -31*target:
        raise ValueError((square, target, trace))


if __name__ == "__main__":
    if M != tuple(zip(*M)):
        raise ValueError("Asymmetric certificate")
    print("Leading minors", *leading_minors(M))
    for k in range(15):
        verify_coefficient(*(int(j == k) for j in range(15)))
    print("Verified both identities on all 15 formal coefficients.")
