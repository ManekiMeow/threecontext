"""Small integer certificates for Theorem 3.93i. No numerical libraries."""
from fractions import Fraction


def dot2(h, g):
    a, b, c = h
    if a <= 0 or a*c <= b*b:
        raise ValueError('bad order-two multiplier')
    x, y, z = g
    return a*x + 2*b*y + c*z


def dot3(h, g):
    a, b, c, d, e, f = h
    det = a*d*f + 2*b*c*e - a*e*e - d*c*c - f*b*b
    if a <= 0 or a*d <= b*b or det <= 0:
        raise ValueError('bad order-three multiplier')
    return sum(k*x*y for k, x, y in zip([1, 2, 2, 1, 2, 1], h, g, strict=True))


def weighted(high, values):
    d, u, r, w, z, a, c, b, p, h, j, l1, l2, l3, l4, l5 = values
    q = 9-p-r
    if high:
        w, h = d-p, p
    rb = r, w, z, a, c, b
    qb = q, u-z, j
    m = d-a-h, d-c, u-b-j
    k = d, 2*c-Fraction(d, 3), 4-u
    if not high:
        return (dot3((102, -122, -113, 398, -100, 346), rb)
                + dot2((50, -122, 302), (p, d-w, h))
                + dot2((50, -113, 268), qb)
                + dot2((302, -284, 268), m)
                + dot2((32, -28, 26), (3*d-3*a, d+3*c, 3*u-3*b))
                + dot2((22, -50, 120), k)
                + 52*(6-r))
    return (dot3((72, -68, -115, 846, -514, 694), rb)
            + dot2((190, -361, 694), qb)
            + dot2((846, -766, 694), m)
            + dot2((48, -126, 340), k)
            + dot2((138, -318, 734), (2*d, w, l1))
            + dot2((142, -322, 734), (2*u, z, l2))
            + dot2((66, -220, 734), (72-2*d-2*u, 3*r-w-z, l3))
            + dot2((8, -66, 556), (u, u-z, l4))
            + dot2((80, -210, 556), (9-u, 3*q-u+z, l5))
            + 734*(r-l1-l2-l3) + 556*(q-l4-l5))


if __name__ == '__main__':
    # Verify both affine identities at zero and the sixteen unit vectors.
    for high, const, slope in [(False, 1242, Fraction(1244, 3)), (True, 2206, 742)]:
        for i in range(-1, 16):
            vals = [int(i == j) for j in range(16)]
            if weighted(high, vals) != const-slope*vals[0]:
                raise ValueError('bad coefficient')
        print(f'0 <= {const} - ({slope})d <= {const-3*slope} < 0')
