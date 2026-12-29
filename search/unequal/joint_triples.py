"""A three-list inequality for a ten. See JOINT_TRIPLES_LISTS.md."""

from math import comb

from unequal import Form


def chosen(d, restrict):
    return d[1] == 4 and (not restrict or d[0] == 3)


def score(d, h, m, restrict):
    """d, h are the A-endpoint degrees towards B and C. m is their C intersection."""
    y, z = chosen(d, restrict), chosen(h, restrict)
    if y and z:
        return min(4, max(-2, 3 * m - 5))
    if y or z:
        k = (h if y else d)[1]
        return int(2 * m >= k) + int(2 * m > k)
    return 0


def rows(s):
    for o, v in sorted(s.views.items()):
        a, b, c = o
        if c != 10:
            continue
        for restrict in False, True:
            count, mass = Form(), Form()
            for p in v.rows(0):
                m = p.counts[1][2]
                if not m:
                    continue
                r = score(p.degree(), p.degree(1), p.counts[2][2], restrict)
                if r:
                    j = p.cell(1, 3)
                    count.add(p.r, comb(a, 2) * r * m)
                    mass.add(p.g[j][j], comb(a, 2) * r)
            # Charge a bad center once per incident selected endpoint, with
            # multiplicity d-1. Empty in the 3–5 degree regime.
            for p in v.rows(1):
                d, k = p.degree(1)
                if p.edges and (d == 2 or k < 3) and chosen(p.degree(), restrict):
                    count.add(p.r, a * b * (d - 1))
                    mass.add(p.g[2][2], a * b * (d - 1))
            yield o, restrict, count, 10 * count - 9 * mass


def apply(s):
    for _, _, count, deficit in rows(s):
        s.pos.extend((count, deficit))
