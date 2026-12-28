"""Generator-free symbolic checks of paths, four-cycles and B8 in ten-event contexts."""

from fractions import Fraction as R
from itertools import combinations, product
from math import comb


class Poly(dict):
    """Integer polynomials. Negative variable names denote formal conjugates."""

    def __add__(a, b):
        out = Poly(a)
        for k, c in b.items():
            out[k] = out.get(k, 0) + c
            if not out[k]:
                del out[k]
        return out

    def __sub__(a, b):
        return a + (-1) * b

    def __rmul__(a, c):
        return Poly((i, c * x) for i, x in a.items() if c * x)

    def __mul__(a, b):
        out = Poly()
        for i, x in a.items():
            for j, y in b.items():
                k = tuple(sorted(i + j))
                out[k] = out.get(k, 0) + x * y
        return Poly((k, x) for k, x in out.items() if x)

    def star(a):
        return Poly((tuple(sorted(-x for x in k)), c) for k, c in a.items())


def var(i):
    return Poly({(i,): 1})


def norm(x):
    return x.star() * x


def total(xs):
    return sum(xs, Poly())


def cs(xs):
    assert len(xs) * total(map(norm, xs)) - norm(total(xs)) == total(
        norm(x - y) for x, y in combinations(xs, 2)
    )


def paths():
    # The last mark on each side solves the complex state-sum equation.
    t = var(0)

    def side(k, start):
        xs = list(map(var, range(start, start + k - 1)))
        return xs + [t - total(xs)]

    for k in range(1, 10):
        for l in range(1, 11 - k):
            a, b = side(k, 1), side(l, 11)
            cs(a)
            cs(b)
            terms = [x + y for x, y in product(a, b)]
            assert total(norm(q) for q in terms) == (
                l * total(map(norm, a)) + k * total(map(norm, b)) + 2 * norm(t)
            )
            assert total(q.star() * t for q in terms) == (k + l) * norm(t)
            assert total(norm(t) for q in terms) == (k * l) * norm(t)
    print("Both conjugations and all 45 positive degree pairs with sum at most ten passed.")


def cycles():
    for m in range(11):
        a, b = [list(map(var, range(s, s + m))) for s in (1, 11)]
        terms = [x.star() * y for x, y in zip(a, b)]
        cs(terms)
        same = total(norm(v) for v in terms)
        coherent = norm(total(terms))
        det = total(map(norm, a)) * total(map(norm, b)) - coherent
        remainder = total(norm(a[i] * b[j] + a[j] * b[i]) for i, j in combinations(range(m), 2))
        assert det - 2 * (same - coherent) == remainder
        if m <= 1:
            assert same == coherent
        # The factor 9 converts the same-context average to a partner sum.
        for sign in (-1, 1):
            # Real amplitudes are represented by x+conj(x).
            p = var(21) + var(-21)
            q = sign * (var(22) + var(-22))
            n = total(norm(p * x + q * y) for x, y in zip(a, b))
            d = same - coherent
            z = 2 * 9 * d
            assert 81 * 10 * n - 10 * z == 90 * (
                9 * (n - (norm(p) + norm(q)) * det)
                + (9 * (norm(p) + norm(q)) - Poly({(): 1})) * det
                + remainder
            )
    print("All 0 to 10 centers and both cancellation signs passed.")


def spectrum():
    # Each word of length <=3 collapses in cyclic trace. Two distinct
    # letters contribute the trace Q/6 averaged over context permutations.
    def moment(j):
        ans = Poly()
        for w in product(range(3), repeat=j):
            if len(set(w)) == 1:
                ans += Poly({(): 10})
            elif len(set(w)) == 2:
                ans += R(1, 6) * var(1)
        return ans - Poly({(): 3**j})

    removed = [Poly({(): 18}) + var(2)] + [moment(j) for j in (1, 2, 3)]

    def tr(j):
        return total((comb(j, k) * 2**k * (-3) ** (j - k)) * removed[k] for k in range(j + 1))

    assert tr(1) == (-3) * var(2)
    assert tr(2) == 4 * var(1) + 9 * var(2) - Poly({(): 78})
    assert tr(3) + 3 * tr(2) == Poly({(): 6})
    u, v = R(3, 2), R(11, 10)
    assert u * u * (3 - u) == R(27, 8) == u * (3 - u) ** 2
    assert u * u + u**3 / 9 == R(21, 8)
    assert 2 * u + u * u / 3 == R(15, 4) < 4
    assert min(v * v * (3 + v) + 2, 4 * v * v + 8 * v**3 / 9) > 6
    assert (3 + v) / 2 == R(41, 20) and R(78 + 3, 4) == R(81, 4)
    assert 3 * u**2 / 9 == R(3, 4) and R(8, 9) * u == R(4, 3)
    print("Reduced trace identities and spectral constants passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    paths()
    cycles()
    spectrum()
