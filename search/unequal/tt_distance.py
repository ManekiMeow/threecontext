"""An order eleven determinant threshold when a row pair has distance three."""

from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from math import isqrt, lcm

from order_eleven import block, parts, weight

SCALE = 1024**2


def fixed_pair(order, threshold):
    best = checked = 0
    target = threshold * SCALE
    for p in parts(order - 2):
        B = block(p)
        weights = [weight(i) for i in p]
        t = sum(weights)
        lo = max(0, 4 * t - 1)
        assert 36 * B < target
        if B * (96 - 12 * lo) < target:
            continue
        assert B * (96 - 6 * (lo + 4 * t - 1 + F(8, 3))) < target
        # The two fixed rows attach by -1 or 3. Scale W by den*(den-total).
        den = lcm(*(w.denominator for w in weights))
        a = [int(den * w) for w in weights]
        rem = den - sum(a)
        unit = den * rem

        def row(z):
            h = sum(k * i for k, i in zip(a, z))
            x = h * h + rem * sum(k * i * i for k, i in zip(a, z))
            return z, h, x

        rows = [row(z) for z in product((-1, 3), repeat=len(p))]
        rows = [r for r in rows if B * (96 - 6 * (F(r[2], unit) + lo)) >= target]
        for (z, h, x), (v, k, y) in combinations_with_replacement(rows, 2):
            c = 5 * unit + h * k + rem * sum(w * i * j for w, i, j in zip(a, z, v))
            d, r = divmod(B * ((11 * unit - x) * (11 * unit - y) - c * c), unit**2)
            assert not r
            best = max(best, d)
            if d >= target:
                assert max(x, y) < 11 * unit
                checked += 1
                if order == 11:
                    assert isqrt(d) ** 2 != d
    assert best % SCALE == 0
    print(order, "bound divided by 1024²", best // SCALE, "pairs reaching threshold", checked)
    return best // SCALE


def check():
    assert 64 * max(map(block, parts(7))) < 968 * SCALE
    assert fixed_pair(9, 968) == 968
    assert 64 * 968 < 289**2
    assert fixed_pair(11, 289**2) == 86016
    r = F(928, 100)
    assert 8 < r and r * r * 968 < 289**2
    loss = F(8, 11 - F(8, 32))
    assert 2 * loss < 2
    assert 86016 * (r**2 - (r - 8 + loss) ** 2) < 289**2 * (16 * r - 64)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
