"""Small rational projection examples and scalar checks. No event feasibility claim."""

from fractions import Fraction as F
from itertools import permutations
from math import lcm

from audit_h33 import psd_rank


def mm(A, B):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*B)] for row in A]


def prod(*factors):
    m, *others = factors
    for v in others:
        m = mm(m, v)
    return m


def add(A, B, c=1):
    return [[x + c * y for x, y in zip(a, b)] for a, b in zip(A, B)]


def scale(c, A):
    return [[c * x for x in a] for a in A]


def tr(A):
    return sum(a[i] for i, a in enumerate(A))


def inv(A):
    (a, b), (c, d) = A
    return scale(F(1, a * d - b * c), [[d, -b], [-c, a]])


def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def check_psd(A, rank):
    den = lcm(*(x.denominator for row in A for x in row))
    assert psd_rank([[int(x * den) for x in row] for row in A]) == rank


def test_block():
    # In coordinates (A basis, B projections of it, C projections of it)
    # the Gram is rational. These coordinates are redundant by two.
    I = eye(2)
    O = scale(0, I)
    mu = F(1, 16)
    P = scale(F(1, 64), [[44, 4], [4, 2]])
    N = add(I, P, -1)
    J = [[F(1), N[0][1] / N[0][0]], [0, 0]]
    assert mm(J, J) == J and mm(N, J)[0][1] == mm(N, J)[1][0]
    L = add(scale(F(1, 3), mm(N, add(I, J))), I, -mu)
    assert mm(P, L) != mm(L, P)
    G = [[I, P, L], [P, P, scale(-mu, I)], [L, scale(-mu, I), L]]

    def assemble(block):
        return [sum(r, []) for row in block for r in zip(*row)]

    check_psd(assemble(G), 4)

    def project(i):
        B = [[O] * 3 for _ in range(3)]
        B[i] = [mm(inv(G[i][i]), m) for m in G[i]]
        return assemble(B)

    A, B, C = ps = [project(i) for i in range(3)]
    D = C0 = X = F(0)
    for a, b, c in permutations(ps):
        assert prod(a, b, c, a) == scale(-mu, a)
        m = add(prod(a, b, a), a, -F(1, 4))
        D += tr(mm(m, m))
        C0 += tr(prod(a, b, a, c))
        X += tr(prod(a, b, c, b, c)) / 2
    u, v, w = [1 - tr(mm(a, b)) for a, b in ((A, B), (A, C), (B, C))]
    assert u * v * w == mu
    s = u + v + w
    delta = 1 - 8 * mu
    d = 1 + 4 * mu - s
    z = u * v + v * w + w * u
    assert 0 < d < F(3, 25) * delta
    assert C0 == 2 * (z - 3 * mu)
    assert X == -mu * (3 - s)
    assert D == F(15, 4) - (3 + 4 * mu) * s + 2 * s * s - 4 * z
    assert D + 2 * C0 == F(11, 4) - 12 * mu + 16 * mu**2 - (1 + 12 * mu - 2 * d) * d
    S = add(scale(2, add(A, add(B, C))), eye(6), -3)
    s2 = mm(S, S)
    h = add(s2, eye(6), -delta)
    # Restrict the quartic to the projection span.
    quartic = add(mm(h, h), add(add(scale(2, s2), S, -4), eye(6), 3 - delta), -2 * d)
    assert mm(assemble(G), quartic) == scale(0, eye(6))
    U = [tr(prod(*([S] * n))) - 2 * (-3) ** n for n in range(1, 6)]
    assert U[:4] == [0, 4 * delta + 8 * d, -24 * d, 4 * delta**2 + (24 + 24 * delta + 32 * d) * d]
    print("Nonaligned 4D block checked. Excess after 7 trines:", 2 * d)


def one_transfer():
    I = eye(2)
    V = [[F(1, 8), 0], [0, F(1, 6)]]
    J = [[F(1, 12), F(1, 120)], [F(1, 120), F(1, 12)]]
    M = add(V, J, -1)
    K = add(M, mm(V, V), -1)
    check_psd(K, 2)
    D = inv(add(I, prod(J, inv(K), J)))
    P = add(I, D, -1)
    assert prod(J, add(inv(P), I, -1), J) == K
    t = tr(mm(D, J))
    y = tr(mm(K, inv(M)))
    assert t == F(229967, 1675504) and y == F(751, 588)
    d = tr(P) + tr(mm(D, M)) + y - 2 + 2 * t
    assert d == F(-4075, 246299088)
    assert 0 < (1 - t) / 7 < F(1, 8)
    print("One Hermitian compression, negative excess:", 2 * d)


def scalars():
    c = F(7937, 10000)
    assert c**3 < F(1, 2)
    assert F(5, 2) - 3 * c < F(3, 25)
    assert F(11, 4) + F(1, 16) - 3 * c**2 < F(37, 40)
    assert 3 * c + F(1, 4) - 1 > F(8, 5)
    assert (F(23, 32) ** 2 - 4 * F(9, 512)) == F(457, 1024)
    assert F(5, 4) - F(9, 32) - F(31, 64) - F(128, 279) == F(457, 17856)
    print("Scalar comparisons passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    scalars()
    one_transfer()
    test_block()
