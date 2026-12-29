"""C1: own proof table for profiles.cap at the degrees 3..5 and the sizes (10,10), (10,11), (11,10).

For weights l+m+n = 1 one has p <= l^2 x + m^2 y + n^2 z (z = 1-x-y), x,y = masses of the two neighbourhoods.
Mass box: 1-(N-k)/9 <= x <= k/9.  The right side is linear in (x,y): its maximum over the box is at a corner.
For every case I look for the optimal (x,y,z) by a rational search over candidates and then verify the bound by the
corner test only (this is the proof; the search is irrelevant)."""
import sys
from fractions import Fraction as Q
from itertools import product
sys.dont_write_bytecode = True
R = "../../../unequal"

def box(N, k):
    return max(Q(0), 1 - Q(N - k, 9)), min(Q(1), Q(k, 9))

def own(targets, d):
    (x0, x1), (y0, y1) = box(targets[0], d[0]), box(targets[1], d[1])
    best = None
    # candidates for the optimal point (only used to propose weights)
    for x in {x0, x1, Q(1, 3), None}:
        for y in {y0, y1, Q(1, 3), None}:
            if x is None and y is None:
                X = Y = Q(1, 3)
            elif x is None:
                X, Y = (1 - y) / 2, y
            elif y is None:
                X, Y = x, (1 - x) / 2
            else:
                X, Y = x, y
            Z = 1 - X - Y
            if min(X, Y, Z) <= 0:
                continue
            w = [1 / X, 1 / Y, 1 / Z]
            t = sum(w)
            l, m, n = (u / t for u in w)
            assert l + m + n == 1
            up = max(l * l * a + m * m * b + n * n * (1 - a - b) for a in (x0, x1) for b in (y0, y1))
            # is the proposal attained (exactness)?
            att = x0 <= X <= x1 and y0 <= Y <= y1 and 1 / t == up
            if best is None or up < best[0]:
                best = (up, (l, m, n), att)
    return best

sys.path.insert(0, R)
from profiles import cap
print("targets degrees  10p<=   weights l:m:n   attained   equals profiles.cap")
for T in ((10, 10), (10, 11), (11, 10)):
    for d in product((3, 4, 5), repeat=2):
        up, w, att = own(T, d)
        den = 1
        for u in w:
            den = max(den, u.denominator)
        c = cap(T, d)
        print(T, d, 10 * up, float(10 * up), [str(u) for u in w], att, c == 10 * up)
        assert c == 10 * up and att
