"""Small exact checks for Proposition 3.48bi. No third-party dependencies."""

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

from fractions import Fraction as F
from itertools import product
from math import prod

# Multiquadratic ring, bit masks indicating radicals.
def scalar(x):
    return (x,) + (0,) * 7


def root(mask, x):
    return tuple(x * (i == mask) for i in range(8))


def add(*xs):
    return tuple(map(sum, zip(*xs)))


def mul(a, b):
    c = [0] * 8
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[i ^ j] += x * y * prod(
                        r for k, r in enumerate([3, 7, 15]) if (i & j) & (1 << k)
                    )
    return tuple(c)


def mat(diag, entries):
    m = [[scalar(x * (i == j)) for i in range(4)] for j, x in enumerate(diag)]
    for i, j, v in entries:
        m[i][j] = m[j][i] = v
    return m


def lin(*pairs):
    return [[add(*(mul(scalar(c), m[i][j]) for c, m in pairs))
             for j in range(4)] for i in range(4)]


def mm(a, b):
    return [[add(*(mul(x, y) for x, y in zip(row, col))) for col in zip(*b)]
            for row in a]


def tr(*ms):
    a, *rest = ms
    for b in rest:
        a = mm(a, b)
    return add(*(a[i][i] for i in range(4)))


def data(a):
    # Projections and S are scaled by 16.
    b, c = [mat([10, 6, 14, 2], [(0, 1, root(4, k)), (2, 3, root(2, k))])
            for k in [-2, 2]]
    I = mat([16] * 4, [])
    S = lin((2, a), (2, b), (2, c), (-3, I))
    assert tr(a, b, c) == scalar(-16**3 // 8)
    x = add(tr(S, S), scalar(-2 * 16**2))  # scale 4·16²
    W = R = D = scalar(0)
    for A, B, C in [(a, b, c), (b, c, a), (c, a, b)]:
        assert mm(A, A) == lin((16, A))
        assert tr(A) == scalar(32)
        K = lin((1, mm(B, C)), (-1, mm(C, B)))
        W = add(W, tr(A, S, S, A, S, S))  # scale 3·16⁶
        R = add(R, mul(scalar(-1), tr(A, K, A, K)))  # scale 16⁶
        D = add(D, mul(scalar(2), tr(A, B, A, B)),
                mul(scalar(-16**2), tr(A, B)), scalar(16**4 // 4))  # scale 16⁴
    return [x, W, R, D]


def check(samples, target):
    for vectors, t, scale in zip(zip(*samples), target,
                                 [4 * 16**2, 3 * 16**6, 16**6, 16**4]):
        assert add(*vectors) == scalar(len(samples) * t * scale)


check([data(mat([4, 16, 0, 12], [(0, 3, root(1, 4))]))],
      [F(1, 4), F(5, 8), F(45, 512), F(51, 64)])
# Average signs with bias 8/sqrt(105). The sign-dependent component
# is proportional to sqrt(105), at bit mask 6.
def biased(plus, minus):
    result = []
    for p, m in zip(plus, minus):
        assert p[0] == m[0] and p[6] == -m[6]
        assert all(p[i] == m[i] == 0 for i in [1, 2, 3, 4, 5, 7])
        result.append(scalar(m[0] + 8*m[6]))
    return result


check([biased(*(data(mat([1, 15, 1, 15], [(0, 3, root(4, 1)), (1, 2, root(4, k))]))
       for k in [1, -1]))], [0, F(377, 512), F(3465, 16384), F(453, 1024)])

for row in [('.07513837', '.81821755', '.02772622', '1.12082797'),
            ('.07918556', '.82478544', '.02803727', '1.11692747'),
            ('.07969310', '.82032261', '.02830110', '1.11551635'),
            ('.08917819', '.83912837', '.04546245', '1.07818752')]:
    for shifts in product([-1, 1], repeat=4):
        x, W, R, D = [F(v) + F(i, 10**5) for v, i in zip(row, shifts)]
        c = 4*x
        f = (R - c*F(45, 512))/F(3465, 16384)
        b = 2*(1 - W - c*F(3, 8) - f*F(135, 512))
        a = 1 - c - f - b
        da = (D - F(37, 32)*b - F(51, 64)*c - F(453, 1024)*f)/a
        assert min(a, b, c, f) > 0 and F(3, 8) < da < F(11, 8)
print("Projection examples and all four boxes verified")
