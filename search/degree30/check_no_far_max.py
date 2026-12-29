"""Exact scalar and Gram checks for the far partner at a maximum."""

from fractions import Fraction as Q


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def quad(A, x):
    return dot(x, [dot(row, x) for row in A])


def one_contact(L, d, v, f):
    M = [
        [Q(8, 9), -Q(1, 6), Q(2, 3), 1, 0, 0],
        [-Q(1, 6), Q(3, 4), Q(1, 2), 0, Q(1, 2), 1],
        [Q(2, 3), Q(1, 2), L - 1, 3, d, f],
        [1, 0, 3, 3, v, 0],
        [0, Q(1, 2), d, v, d, 0],
        [0, 1, f, 0, 0, f],
    ]
    assert quad(M, [2, 16, 5, -2, -8, -10]) == 25 * L - 16 * d + 32 * v - Q(2257, 9)


def pair(w, a, b, c, d, e, f):
    def common(u, v):
        x, y = dot(a, u), dot(b, v)
        z = a[0] * b[1] - a[1] * b[0]
        return (Q(x * b[1] - y * a[1], z), Q(y * a[0] - x * b[0], z))

    def cost(u):
        return dot(u, u) - 2 * dot(u, w)

    assert dot(c, f) == dot(d, e) == 0
    K = 10 * dot(w, w) + dot(a, a) + dot(b, b) + 2 * (dot(a, w) + dot(b, w))
    K -= 2 * (dot(a, c) + dot(b, d) + dot(a, e) + dot(b, f))
    B = [cost(c), cost(d), cost(common(c, d))]
    C = [cost(e), cost(f), cost(common(e, f))]
    assert min(B) + dot(w, w) >= 0 and min(C) >= 0
    assert min(B[:2]) >= 0 and B[2] <= sum(B[:2])
    assert C[2] <= sum(C[:2])
    return K, B, C


def finish(case, a, b, d, f, g, x, y, h, j, z, w, A, D, E):
    n = (3, 3, 2)
    beta = [Q(m, 2) - Q(2, 3) for m in n]
    M = [[Q(0) for _ in range(6)] for i in range(6)]
    for i in range(3):
        for k in range(3):
            s = int(i == k)
            M[i][k] = s - Q(1, 6)
            M[i][k + 3] = M[k + 3][i] = Q(2, 3) * s + beta[k] / 6
            M[i + 3][k + 3] = s * n[i] - beta[i] * beta[k] / 2
    u = (a, a, b, d, d, 0)
    v = (f, -f, 0, g, -g, 0)
    norm = quad(M, u) + quad(M, v)
    assert norm == (Q(21352, 3), Q(3839, 18))[case]
    B = [(0, 0), (x, y), (x, -y), (h, 0), (j, 0), (z, w), (z, -w)]
    target = [A, A, D, E, E, 0]
    for mask, (r, s) in enumerate(B):
        if mask == 0 or (not case and mask == 3):
            continue
        row = [r * u[i] + s * v[i] - target[i] for i in range(6)]
        # On the three allowed entries the mismatch is a multiple of
        # (2,2,2,-1,-1,-1), i.e. (3) in the note.
        factors = {Q(row[i], 2) if mask >> i & 1 else -row[i + 3] for i in range(3)}
        assert len(factors) == 1
    mix = 2 * A + D + Q(13, 3) * E
    assert mix == (7112, Q(706, 3))[case]
    t = x * x + y * y
    assert t == z * z + w * w
    if case:
        assert h * h + j * j - 2 * t == -19
    cost = (6 - 2 * case) * t + case * h * h + (1 + case) * j * j
    assert cost == (7105, 257)[case]
    assert norm - 2 * mix + cost == (-Q(5, 3), -Q(7, 18))[case]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    assert Q(1, 12) + Q(25, 28) + Q(1, 24) > 1
    assert Q(7, 27) + Q(1, 4) + Q(1, 2) > 1
    for args in [(0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]:
        one_contact(*args)
    assert 10 + 240 - Q(2257, 9) == -Q(7, 9)
    K, B, C = pair((5, 0), (10, 6), (10, -6), (6, 5), (6, -5), (6, Q(36, 5)), (6, -Q(36, 5)))
    assert K == -Q(254, 5) and B == [1, 1, -9] and C == [Q(696, 25), Q(696, 25), Q(2064, 625)]
    assert K + dot(B, [2, 2, 2]) + dot(C, [1, 1, 2]) == -Q(1572, 625)
    K, B, C = pair((2, 3), (6, 2), (2, 9), (5, 0), (0, 6), (7, 0), (0, 7))
    assert K == -25 and B == [5, 0, -Q(783, 125)] and C == [21, 7, Q(567, 125)]
    assert K + dot(B, [2, 1, 2]) + dot(C, [0, 1, 3]) == -Q(173, 25)
    finish(0, -72, -8, 36, 44, -24, -14, 28, 0, 35, 14, 28, 2240, 1904, 168)
    finish(1, 14, 2, -7, 7, -4, 2, 6, 5, -6, -2, 6, 70, 52, 10)
    print("All maximum-partner checks passed")
