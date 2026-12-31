"""Use the marked partitions for a six pointing into a ten. See SIX_PROFILES.md."""

from joint_edge_totals import _moments
from joint_five_marks import _positive, _weights
from joint_walk import marks
from unequal import total


def sixes(o, d):
    return (
        "I"
        if any(size == 10 and k == 6 for size, k in zip(o[1:], d, strict=True))
        else ""
    )


def into_tens(s):
    """Count all sixes pointing to a ten, before ordering or averaging the physical tens."""
    for o, v in s.views.items():
        for d in sorted({p.degree() for p in v.rows(0)}):
            if (o, d) > ((o[0], o[2], o[1]), d[::-1]):
                continue
            for sign, k in [(1, 0), (-1, 1)]:
                w = _weights(s, o, d, "I", {"I": k}, sixes)["I"]
                _positive(s, o, d, [None if z is None else sign * z for z in w])


def eleven(s):
    """In the eleven the triple has one further common neighbor and six single contacts."""
    o, d = (11, 10, 10), (6, 3)
    v = s.views[o]
    if not any(True for p in v.rows(0, d)):
        return
    base = _moments(s, o, d)
    same = [(p.counts[2][2], marks(s, o, p)) for p in v.rows(0, d)]
    b = [(p.counts[2][2], marks(s, o, p)) for p in v.rows(1, d) if not p.edges]
    for j, f in enumerate(base):
        repeat = 10 * total(w[j] for n, w in same if n == 3)
        singles = 10 * total(w[j] for n, w in same if n == 1)
        s.eq.append(repeat - f)
        s.eq.append(singles - 6 * f)
        if j != 5:
            common = 10 * total(w[j] for n, w in b if n == 3)
            s.eq.append(common - f)


def apply(s):
    n = len(s.ids)
    into_tens(s)
    eleven(s)
    if n != len(s.ids):
        raise ValueError("Install covariance first")


def diagnostic(s, x):
    """Measure which ordered profiles in a previous proposal are now forbidden."""
    from collections import Counter
    from itertools import permutations

    import six_profiles

    count = Counter()
    for o in permutations((10, 10, 11)):
        a, b, _ = o
        for p in s.views[o].pairs.values():
            dest = p.colours[1]
            record = o, dest, bool(p.edges), p.counts
            factor = a * b / 2 if dest else a * (a - 1) / 4
            w = factor * sum(v * x[i] for i, v in p.r.items())
            if not six_profiles.allowed_pair(record):
                label = "degree"
            elif not six_profiles.keep(record):
                label = "lists"
            else:
                label = "kept"
            count[label] += w
    return count


def base(*, sectors=False, rows=None):
    """All four possible counts and every direction, with the new profile restrictions."""
    import joint_five_cover
    import joint_six
    import joint_triples_cover as cover
    import joint_walk
    import six_profiles

    s = joint_six.base(
        witness=True, rows=six_profiles.current() if rows is None else rows
    )
    n = len(s.ids)
    apply(s)
    joint_walk.apply(s)
    joint_five_cover.apply(s)
    order = (10, 11, 10)
    for key, block in cover.rows(s, order, partner=True, triples=False, companion=True):
        s.blocks.append(block)
        s.pos.extend(cover.deficits(order, key, block))
    eleven_order = (11, 10, 10)
    if any(True for p in s.views[eleven_order].rows(0, (6, 3))):
        vals = _moments(s, eleven_order, (6, 3))
        s.pos.append(270 * vals[0] - 100 * vals[4])
    if sectors:
        import joint_sectors

        joint_sectors.apply(s)
    else:
        original(s)
    if n != len(s.ids):
        raise ValueError("unmatched variable")
    s.dedup()
    return s


def original(s):
    import joint_endpoint
    import joint_hub
    import joint_same
    import joint_selected

    s.eq.extend(row for _, row in joint_endpoint.balances(s))
    for o in sorted(s.views):
        if o[1] <= o[2]:
            _, matrix = joint_endpoint.build(
                s, o, group=lambda d: (d[0] >= 4, d[1] >= 4)
            )
            if matrix:
                s.blocks.append(matrix)
    joint_same.apply(s, threshold=6)
    for o in sorted(s.views):
        if o[0] <= o[2]:
            _, block = joint_selected.build(
                s, o, 2, group=lambda d: (d[0] >= 4, d[1] >= 4)
            )
            s.blocks.append(block)
    joint_hub.reduced(s)
