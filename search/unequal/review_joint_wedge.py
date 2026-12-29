"""Couple the two ordered defect tests of same-context partners by exterior squares.

Requires joint_spectral. See JOINT_REVIEW_WEDGE.md.
"""

from joint_spectral import pair


def matrix(s, o, p, k=9):
    """Two direct sums of bivectors, on the same scale 100 as joint_defect_pair."""
    if p.colours[1] or type(k) is not int or k <= 0:
        raise ValueError("Requires distinct same-context partners and positive integer k")

    def get(label):
        return pair(s, o, p, label)

    # x, y are the two masses at scale ten. q = 100 times their unscaled product.
    x, y = p.g[1][1], p.g[2][2]
    q = get("product")
    H = get("norm") + get("norm_other") + 2 * get("mix")
    z = p.inner([2], p.proj(0, 1)) + p.inner([2], p.proj(0, 2))
    t = p.inner(p.proj(0, 1), p.proj(1, 2)) + p.inner(p.proj(0, 2), p.proj(1, 1))
    # w = 100(|s|^2 - 9 p_i p_j), with s=<g_j,Sg_i>.
    w = 400 * H - 120 * z
    delta = w + 40 * t
    m00 = 100 * p.r - 10 * (x + y)
    m01 = m00 - 80 * y - w
    m10 = m00 - 80 * x - w
    m11 = 100 * p.r - 90 * (x + y) + 81 * q - 100 * get("path_norm")
    return [[m00 + k * m01, k * delta], [k * delta, k * m10 + (k * k) * m11]]


def apply(s, *, k=9, full=False):
    """Add the scalar test, or the full two-column matrices."""
    n = len(s.ids)
    seen = set()
    for o, v in sorted(s.views.items()):
        for p in v.rows(0):
            M = matrix(s, o, p, k)
            if full:
                s.blocks.append(M)
            else:
                r = M[0][0] + M[1][1] - 2 * M[0][1]
                key = tuple(sorted((i, c) for i, c in r.items() if c))
                if key and key not in seen:
                    seen.add(key)
                    s.pos.append(r)
    if n != len(s.ids):
        raise ValueError("Missing spectral pair moments")
