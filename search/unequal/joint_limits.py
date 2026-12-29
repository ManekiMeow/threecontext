"""Global consequences at two tens, independent of the existing certificate row order."""

from joint_angles import localize, moments, trace
from joint_spectral import pair, root, degrees
from joint_density import cap
from unequal import total


def defect(s):
    """Mean of the row and column Gram defects. They are identically equal."""
    (c,) = [k for k in s.context_sizes if k != 10]
    return 90 * total(
        (10 - 2 * (p.degree()[0] + p.degree(1)[0]) + 4 * p.counts[1][2]) ** 2 * p.r
        for p in s.views[10, 10, c].rows(0)
    )


def apply(s, *, low=False, principal=True, floors=True, sign_gap=True):
    """Append after joint.extend. low=True assumes a degree <=2 between tens."""
    if s.context_sizes.count(10) != 2:
        raise ValueError("Requires two tens and a different third size")
    (c,) = [k for k in s.context_sizes if k != 10]
    o = 10, 10, c
    q = s.spectral_traces[0]
    _, e, _, _ = moments(s, o)
    d2 = e - 4 * s.one + 4 * trace(s, o, "cbc")
    k = 206 if low else 117
    s.pos.extend(
        [
            defect(s) - (192 if sign_gap else 0) * s.one,
            500 * (q - 18 * s.one) - 1000 * d2,
            (1000 + k) * (22 * s.one - q) - 2000 * d2 - 2 * k * s.one,
            500 * (22 * s.one - q) - k * s.one,
        ]
    )
    if principal:
        localize(s, (10, 10), 9997, 10000)
    if not floors:
        return
    # In a ten t = 10 p. Every omitted singleton has t > 2431/9000.
    # In an eleven we may omit a pair, with the same bound on t+t'.
    for o, v in s.views.items():
        a, b, c = o
        if a == 11:
            for p in v.rows(0):
                s.pos.append(9000 * (p.g[1][1] + p.g[2][2]) - 2431 * p.r)
        if a != 10:
            continue
        for dest in (0, 1):
            for p in v.rows(dest):
                t, r = p.g[1][1], p.r
                s.pos.append(9000 * t - 2431 * r)
                y = pair(s, o, p, "product")
                w = p.g[2][2]
                n, m = cap(s.views[b, a, c] if dest else v, p.degree(1))
                s.pos.append(9000 * y - 2431 * w)
                s.pos.append(9000 * (n * t - m * y) - 2431 * (n * r - m * w))
                for j, (side, mask) in enumerate(p.cells, 3):
                    if o[side] == 10:
                        count = p.counts[side][mask - 1]
                        s.pos.append(9000 * p.g[j][j] - 2431 * count * r)
        for d in degrees(v):
            n, m = cap(v, d)
            r, t, h = (root(s, o, d, name) for name in ("r", "t", "second"))
            s.pos.append(9000 * (n * t - m * h) - 2431 * (n * r - m * t))
