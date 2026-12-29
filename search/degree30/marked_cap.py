"""Theorems 3.48bn-bo. Apply after sign_kernel and angle_measures."""

from math import comb

from model import total
from signed_angles import interval


def marked(s, j):
    """Power sum of m = 3 + s on the marked spectrum of S."""
    return (18 * 3**j) * s.var("four", "frame", "u", 2, j)


def graph(s):
    """Closed relaxations of the graph bounds, with the overlap line."""
    Q = 32 * s.var("four", "sum", "Q")
    s.pos.append(200 * Q - 3617 * s.one)
    s.pos.append(7 * s.one - 4 * marked(s, 1))
    s.pos.append(3969 * s.one - 196 * Q - 240 * marked(s, 1))
    # This additional localizing matrix uses the graph-specific support
    # m_j <= e <= 7/4. The original lower matrix remains in sign_kernel.
    seq = [7 * marked(s, k) - 4 * marked(s, k + 1) for k in range(7)]
    s.blocks.append([[seq[i + j] for i in range(4)] for j in range(4)])


def fifth(s):
    """9000 times the unmarked E inequality, averaged over pairs."""
    def v(j):
        return s.var("four", "frame", "u", 0, j)

    def u(j):
        return s.var("four", "frame", "u", 1, j)

    h6 = 60 * s.var("four", "principal", "mu", 1) - 32 * s.var("four", "sum", "Q") - 6 * s.one
    P = 9 * marked(s, 1) - 6 * marked(s, 2) + marked(s, 3)
    s.pos.append(
        162000 * (v(5) - u(5)) - 81000 * (v(4) + u(4))
        + 135000 * (u(3) - v(3)) + 625 * h6 + 576 * s.one - 36 * P
    )


def support(s):
    """These three tests use ordering and e <= 2, without a low event."""
    def kernel(a, i, j):
        if a == 2 and i > j:
            return kernel(a, j, i)
        scale = 27 * (2 if a == 1 else 3)**i * 3**j
        return scale * s.var("four", "frame", "k", a, 2, i, j)

    def order(i, j):
        return 3 * kernel(1, i, j) - kernel(1, i + 1, j) - kernel(1, i, j + 1)

    def difference(i, j):
        return kernel(2, i + 2, j) - 2 * kernel(2, i + 1, j + 1) + kernel(2, i, j + 2)

    def distinct(i, j):
        return 2 * difference(i, j) - difference(i + 1, j) - difference(i, j + 1)

    for f, n in [(order, 3), (distinct, 2)]:
        keys = [(i, j) for i in range(n) for j in range(n - i)]
        s.blocks.append([[f(i + k, j + l) for i, j in keys] for k, l in keys])
    s.pos.append(2 * s.one - marked(s, 1))


def angle(s):
    """Moment matrices for the sorted comparison m_j <= 2(1-kappa_j)."""
    def gap(a, j):
        return 9 * s.var("four", "angle_gap", a, j)

    def moment(j):
        # 2(1-kappa) = 1 - (2kappa-1). The two lists have total length nine.
        a = total(comb(j, k) * (gap(1, k) + (-1)**k * gap(0, k)) for k in range(j + 1))
        return (60 // j) * (a - marked(s, j))

    interval(s, [moment(j) for j in range(1, 7)], top=20)


def apply(s, *, dim=False, joint=False):
    # The unmarked dimension-19 model already has the original fifth row
    # and a stronger lower bound on Q. It has no marked variables.
    if dim:
        return
    graph(s)
    fifth(s)
    support(s)
    if joint:  # Requires the signed_angles variables.
        angle(s)
