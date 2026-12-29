"""Cross tests between sign_kernel and angle_measures. All coefficients are integers."""

from itertools import pairwise
from math import comb

from model import Form, total


def interval(s, m, top=10):
    """Truncated moments on [0,top/10]."""

    def hankel(a):
        n = (len(a) + 1) // 2
        s.blocks.append([[a[i + j] for i in range(n)] for j in range(n)])

    if len(m) % 2:
        hankel(m)
        hankel([top * x - 10 * y for x, y in pairwise(m[1:])])
    else:
        hankel(m[1:])
        hankel([top * x - 10 * y for x, y in pairwise(m)])


def apply(s, entry, *, dim=False):
    from curvature import tables

    t = tables(s)[3]

    def W(d, w):
        return 10 * entry(d, w) - t[d]

    mu = [9 * s.one]
    for j in range(1, 7):
        if j % 2:
            mu.append(10 * s.var("four", "principal", "mu", j))
        else:
            mu.append(total(W(d, ("ba" * (j // 2))[:-1]) for d in t))

    def F(a, j):
        return 18 * (2 if a < 2 else 3) ** j * s.var("four", "frame", "u", a, j)

    V, U = ([F(a, j) for j in range(8)] for a in range(2))
    e = Form() if dim else F(2, 1)
    build(s, mu, V, U, e, dim=dim)


def build(s, mu, V, U, e, *, dim=False):
    # Split the cosines at 1/2, working in the coordinate |2kappa-1|.
    D = [[9 * s.var("four", "angle_gap", a, j) for j in range(7)] for a in range(2)]
    for j in range(7):
        row = total(comb(j, k) * (-1) ** (j - k) * 2**k * mu[k] for k in range(j + 1))
        s.eq.append(D[0][j] + (-1) ** j * D[1][j] - row)
    for d in D:
        interval(s, d)
    # No angle can exceed the negative spectrum in either sorted branch.
    # The upper branch obeys the positive spectrum bound as well.
    for sign, (Y, b) in enumerate(((V, 11), (U, 15))):
        for d in D[: 1 + sign]:
            interval(s, [(60 // k) * (Y[k] - d[k]) for k in range(1, 7)], b)

        # The two lists pooled are weakly majorized by either spectrum,
        # with a possible additive e in the positive stop-loss comparison
        # on [0,1]. The lower branch alone has a compression refinement.
        h = Form() if sign or dim else e
        agg, low = [], []
        for k in range(2, 7):
            c = 60 // (k * (k - 1))
            agg.append(c * (Y[k] - D[0][k] - D[1][k] + k * h))
            low.append(c * (10 * (3 * Y[k] + Y[k + 1] - 6 * D[1][k]) + 71 * k * h))
        interval(s, agg, b)
        interval(s, low, b)

    # At t=0 as well as almost everywhere.
    s.pos.append(U[1] - D[0][1] - D[1][1])
    s.pos.append(3 * U[1] + U[2] - 6 * D[1][1])
    s.pos.append(10 * (3 * V[1] + V[2] - 6 * D[1][1]) + 71 * e)
