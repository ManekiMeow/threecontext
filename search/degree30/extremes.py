"""Common spectral range for every degree and every root word (note 141)."""

from fractions import Fraction as F
from functools import lru_cache

from model import total
from rootwords import words


def bounds(window):
    """Return exact upper bounds for v,u in that order."""
    a, b = map(F, window)
    if not 0 <= a <= b <= F(3, 2):
        raise ValueError("Expected 0 <= left <= right <= 3/2")
    # Supporting lines to (a-v)^2/2. Keep coefficients integral at assembly.
    slopes = [F(i, 8) for i in range(-9, 13)]
    c = min((4 - (1 + k) * a + k*k/2) / (3 - k) for k in slopes)
    if a >= F(1, 2):
        # The corner inequality is monotone on this smaller rectangle.
        # Round v up to a multiple of 1/1000 for integer assembly.
        left, right = 500, 1100
        while left < right:
            j = (left + right) // 2
            y = F(j, 1000)
            if (2-a+y)*(a+y)**2 + 4*(a-y)**2 >= 8:
                right = j
            else:
                left = j+1
        c = min(c, F(right, 1000))
    return min(F(11, 10), c), b


def opposite(s, K):
    """Cross-sign tests through bidegrees of total degree five."""
    def gram(poly, n):
        keys = [(i, j) for i in range(n + 1) for j in range(n + 1 - i)]

        def term(i, j):
            return total(c * K(0, 1, i + k, j + l) for k, l, c in poly)

        s.blocks.append([[term(i + k, j + l) for i, j in keys] for k, l in keys])

    # 4-3v-u with the quadratic and cubic corrections of Theorem 3.48bm.
    base = [(0, 0, 4), (1, 0, -3), (0, 1, -1)]
    square = [(2, 0, -1), (1, 1, 2), (0, 2, -1)]
    cube = [(3, 0, 1), (2, 1, -3), (1, 2, 3), (0, 3, -1)]
    for p, q, r in [(12, 7, 0), (32, 20, 3)]:
        gram([(i, j, m*z) for m, poly in [(p, base), (q, square), (r, cube)]
              for i, j, z in poly if m], 1)
    # Cost left after two distinct positions.
    gram([(0, 0, 6), (2, 0, -3), (0, 2, -3), (3, 0, -1), (0, 3, 1)], 1)
    for k in (-2, -1, 0, 1, 2, 3, 4):
        # Linearize at u-v = k/4, so quadratic test polynomials still fit.
        gram([(0, 0, 128+k*k), (1, 0, 8*k-96), (0, 1, -32-8*k)], 2)


def separate_maximum(s, window, U):
    """Keep the one largest negative magnitude as a probability measure."""
    a, b = map(F, window)
    # The first measure has mass one even for repeated top magnitudes.
    z = [s.one] + [2**j * s.var("four", "largest_negative", j) for j in range(1, 8)]
    rest = [x - y for x, y in zip(U, z)]

    def interval(m, low, high):
        for end, sign in ((low, 1), (high, -1)):
            seq = [sign * (end.denominator * y - end.numerator * x) for x, y in zip(m, m[1:])]
            s.blocks.append([[seq[i+j] for i in range(4)] for j in range(4)])

    # Include the unweighted Hankel even when both ends coincide.
    for m in (z, rest):
        s.blocks.append([[m[i+j] for i in range(4)] for j in range(4)])
    interval(z, a, b)
    interval(rest, F(0), min(b, 2-a))


def localize(s, limits, W, degrees, *, dim):
    """Use the range on all words through length two after removing the state."""
    from sign_kernel import power

    c, b = limits
    basis = words(2)
    for d in degrees:
        if d > d[::-1]:
            continue

        @lru_cache(None)
        def term(x, y, j):
            return total(k * W(d, x[::-1] + w + y) for w, k in power(j))

        def gram(poly):
            def cell(x, y):
                return total(k * term(x, y, j) for j, k in enumerate(poly))

            s.blocks.append([[cell(x, y) for x in basis] for y in basis])

        p, q = c.numerator, c.denominator
        gram((p, -q))
        if dim:
            r, t = b.numerator, b.denominator
            gram((r, t))
            gram((p*r, p*t-q*r, -q*t))


def overlap(s, q_window):
    """Dimension 19 only. Return a window for u and an upper bound on v."""
    from math import lcm

    lo, hi = map(F, q_window)
    if not F(199, 10) <= lo <= hi <= F(81, 4):
        raise ValueError("Expected 19.9 <= left <= right <= 20.25")
    lo -= 20
    hi -= 20
    x = 32 * s.var("four", "sum", "Q") - 20 * s.one
    s.pos.extend([lo.denominator * x - lo.numerator * s.one,
                  hi.numerator * s.one - hi.denominator * x])

    def bound(y, j):
        t = 2 + 4*y
        return t*t/2 + 36*y*y/t if j == 4 else t**3/4 + 75*y*y

    # Chords of the convex fourth and sixth moment bounds.
    for j in (4, 6):
        slope = (bound(hi, j) - bound(lo, j))/(hi-lo) if hi > lo else F(0)
        intercept = bound(lo, j) - slope * lo
        den = lcm(slope.denominator, intercept.denominator)
        m = 18 * 2**j * total(s.var("four", "frame", "u", a, j) for a in (0, 1))
        s.pos.append(int(den * intercept) * s.one + int(den * slope) * x - den * m)


    def magnitude(x, sign):
        # The remaining square sum bounds the absolute cubic sum.
        low, high = 0, 1500
        while low < high:
            mid = (low + high)//2
            z = F(mid, 1000)
            r = 2 + 4*x - z*z
            left = z**3 + sign * 12*x
            if r < 0 or (left >= 0 and left**2 >= r**3):
                high = mid
            else:
                low = mid + 1
        return F(low, 1000)

    a = max(F(0), 18*lo/(2+4*lo))
    b = min(1 + 3*hi, magnitude(hi, -1))
    c = min(1 - 2*lo/3 if lo >= 0 else F(11, 10), magnitude(lo, 1))
    return (a, b), c
