"""Small integer checks in TT_SIGN_UPPER.md, without sign-matrix orientations."""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import isqrt


def b(n):
    return (8 + 2 * n) * 8 ** (n - 1) if n else 1


def inv(n):
    return Q(b(n - 1), b(n))


def conditioned(n, t, minor, loss):
    m = n - t
    return minor * b(m) * (1 - loss / (8 + 2 * m)) ** m


def small(x):
    assert x < (121 * 512) ** 2, x


def det(a):
    """Fraction-free elimination, or zero if not positive definite."""
    a = [list(r) for r in a]
    prev = 1
    for i, row in enumerate(a):
        u = row[i]
        if u <= 0:
            return 0
        for r in a[i + 1 :]:
            for j in range(i + 1, len(a)):
                r[j], rem = divmod(r[j] * u - r[i] * row[j], prev)
                assert not rem
        prev = u
    return prev


def L(a):
    if not a:
        return 2
    v, r = divmod(det(a), 2 ** (2 * len(a) - 1))
    assert not r
    return v


def two_disjoint():
    # Order rows and columns to put two mixed entries on the diagonal.
    for a, d in product((-4, 4), repeat=2):
        for b, c in product((-4, 0, 4), repeat=2):
            sub = [[10, 2, a, b], [2, 10, c, d], [a, c, 10, 2], [b, d, 2, 10]]
            assert det(sub) <= 6400
    assert 144**2 * 6400 == 120**2 * 96**2


def bounds():
    small(b(10))
    for k in range(1, 10):
        n = 10 - k
        assert b(k) * b(n) <= (144 * 512) ** 2
        if k >= 2:
            small(conditioned(k, 2, 64, Q(1, 2)) * b(n))
        if n >= 2:
            small(b(k) * b(n) * (1 - Q(32, 12) * inv(k)))
        if k <= 3:
            r = 1 - 16 * inv(k) * inv(n)
            unbalanced = conditioned(n, 3, 864, Q(10, 9)) * b(k)
            small(unbalanced * r)
            if k == 1:
                small(b(k) * b(n) * r)
                assert unbalanced < (125 * 512) ** 2
            if k == 2:
                assert unbalanced < (132 * 512) ** 2
    for n in (6, 7):
        rem = max(b(k) * b(n - k) for k in range(n + 1))
        small(rem * (64**2 if n == 6 else Q(2048, 5)))
    small(36 * 10**8)
    two_disjoint()


def mats(n):
    for p in product((-2, 2), repeat=(n - 1) * (n - 2) // 2):
        a = [[10 if i == j else 2 for i in range(n)] for j in range(n)]
        for (i, j), v in zip(combinations(range(1, n), 2), p):
            a[i][j] = a[j][i] = v
        yield a


def allp(n):
    return sorted(set((L(a), L([r[1:] for r in a[1:]])) for a in mats(n)))


def sevens():
    """Only unbalanced blocks, switched to start with a negative triangle."""
    opts = [(2, x, y) for x, y in product((-2, 2), repeat=2)]
    ans = set()
    for cols in combinations_with_replacement(opts, 4):
        a = [[10 if i == j else -2 for i in range(7)] for j in range(7)]
        for j, v in enumerate(cols, 3):
            for i, z in enumerate(v):
                a[i][j] = a[j][i] = z
        for signs in product((-2, 2), repeat=6):
            for (i, j), z in zip(combinations(range(3, 7), 2), signs):
                a[i][j] = a[j][i] = z
            ans.add(L(a))
    return ans


def balanced(n):
    return (n + 4) * 2 ** (n - 1)


def check_square(x):
    assert x <= 120**2 or isqrt(x) ** 2 != x, x


def check():
    bounds()
    data = {n: allp(n) for n in range(1, 7)}
    hi = {z for z in sevens() if 28 * z >= 121**2}
    assert hi == {528, 540, 560, 576, 624}, hi
    for k in range(1, 6):
        n = 10 - k
        for x, u in data[k]:
            if k <= 3:
                check_square(x * balanced(n))
                if n == 7:
                    for m in hi:
                        check_square(x * m)
            if k == 1:
                continue
            for z, v in data[n] if n <= 6 else [(balanced(n), balanced(n - 1))]:
                check_square(x * z - u * v)
    print("One-contact block pair counts", {n: len(data[n]) for n in data})
    print("Unbalanced sevens above threshold", sorted(hi))
    print("All scaled determinant magnitudes <= 120")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
