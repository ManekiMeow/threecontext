"""Cauchy between the defect of one event and the centered partner.

See JOINT_DEFECT_PAIR.md. Use after the spectral pair moments.
"""

from joint_spectral import pair


def slack(s, o, p):
    def moment(name):
        return pair(s, o, p, name)

    t, u = p.g[1][1], p.g[2][2]
    base = 100 * p.r - 90 * t - 10 * u
    if p.edges:
        return base - 100 * moment("square") + 60 * p.g[1][2]
    dest = p.colours[1]
    z = p.inner([2], p.proj(0, 1 + dest))
    result = base - 400 * moment("norm") + 120 * z
    if not dest:
        result = result - 400 * moment("norm_other") - 800 * moment("mix")
        result = result + 120 * p.inner([2], p.proj(0, 2))
    return result


def apply(s):
    n = len(s.ids)
    seen = set()
    for o, v in sorted(s.views.items()):
        for p in v.pairs.values():
            row = slack(s, o, p)
            key = tuple(sorted((i, m) for i, m in row.items() if m))
            if key and key not in seen:
                s.pos.append(row)
                seen.add(key)
    if len(s.ids) != n:
        raise ValueError("Missing spectral pair moments")
