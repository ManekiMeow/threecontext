"""Each side of a 39-edge pair has an exceptional pair between high events."""

from itertools import combinations as C
from itertools import product as P
from math import isqrt

from final_defects import mul
from one_defect import det, minor, tails
from tt39_high import rank9
from tt39_one import I, case, columns


def stars(t, D, c):
    a = D - c
    b = a - 2 * c - t
    if min(a, b) < 0 or b + a + c > 9 or c and a > 3:
        return
    r = [-1] * a + [2] * c + [1] * b + [0] * (9 - a - b - c)
    m = 3 - t
    for chosen in C(range(9), m):
        if any(
            i + 1 in chosen and i not in chosen and r[i] == r[i + 1] for i in range(8)
        ):
            continue
        if t and any(r[i] == -1 for i in chosen):
            continue
        if any(r[i] == 2 and ((i in chosen) != bool(t)) for i in range(9)):
            continue
        q = [t] + [int(i in chosen) for i in range(9)]
        yield r, q


def allpatterns(t, D, c):
    for r, chi in stars(t, D, c):
        init = [0] + [1024 * (r[i - 1] + 2 + 4 * chi[i]) for i in range(1, 10)]
        rem = [0] + [3 - r[i - 1] - chi[i] for i in range(1, 10)]
        for L in tails(rem, init, 1):
            if c:
                x = r.index(2) + 1
                if any(
                    ((L[max(x, i)] >> min(x, i)) & 1) != (r[i - 1] == 1)
                    for i in range(1, 10)
                    if r[i - 1] in [-1, 1]
                ):
                    continue
            D2 = t + sum(
                r[j - 1] if i == 0 else ((L[j] >> i) & 1)
                for i, j in C([j for j in I if chi[j]], 2)
            )
            if D2 >= D:
                continue
            if any(
                not any((L[j] >> i) & 1 for i, j in C(tri, 2))
                for tri in C([i + 1 for i, h in enumerate(r) if h == -1], 3)
            ):
                continue
            yield case(r, chi, L, 0)


def reflected(L, q, d):
    N = [[2 * L[i][j] - 3 + (i == 0) + (j == 0) for j in I] for i in I]
    if det([[2 * x + (i == j) for i, x in enumerate(r)] for j, r in enumerate(N)]) <= 0:
        return False
    A = B = [[int(i == j) for j in I] for i in I]
    for _ in range(4):
        U, V, W = mul(A, A), mul(N, mul(B, B)), mul(A, B)
        A = [[2 * x + y for x, y in zip(a, b)] for a, b in zip(U, V)]
        B = [[4 * x for x in row] for row in W]
    z = det([row[:] for row in B])
    if z <= 0:
        return False
    x = [det(B[:i] + [A[i]] + B[i + 1 :]) for i in I]
    if 10 * (2 * sum(x) - min(x)) < 279 * z:
        return False
    assert d > 0
    cols = columns(L, q, d)
    h = det([row[:] for row in A])
    if h <= 0:
        return False
    inverse = mul(B, [[(-1) ** (i + j) * det(minor(A, i, j)) for i in I] for j in I])
    full = 2 * sum(N[i][j] * inverse[i][j] for i in I for j in I)

    def score(V):
        a = [1 - 2 * (i in V) for i in I]
        return sum(a[i] * a[j] * inverse[i][j] for i in I for j in I)

    omit = min(map(score, cols))
    if 4 * h * (sum(x) - min(x)) + z * (full - omit) >= 108 * h * z:
        raise ValueError(L, q, d)
    return True


def run():
    if not __debug__:
        raise ValueError("use ordinary assertions")
    for t, D, c in P(range(2), range(3, 6), range(2)):
        total = r9 = after = sq = 0
        for A, q in allpatterns(t, D, c):
            total += 1
            if not rank9(A, q):
                continue
            r9 += 1
            d = det([r[:] for r in A])
            if d < 0 or d != isqrt(d) ** 2:
                continue
            sq += 1
            after += reflected(A, q, d)
        print(t, D, c, total, r9, sq, after, flush=True)


if __name__ == "__main__":
    run()
