"""A simultaneous test allowing degree two with maximum four. See JOINT_LOW.md."""

import joint_five_marks
import joint_population
import joint_screen
import joint_six
import joint_squares
import joint_triples_threshold
import joint_triples_witness
from joint_spectral import degrees
from unequal import total


def weights(s, *, compact=False, upper_only=False):
    """Multiply population and root marks by D-1 and 4-H in physical order."""
    gram, centre = joint_population.rows(s)
    labels = sorted({i for i, j in centre})
    tests = [
        (1, 1, lambda size, d: min(d) == 2),
        (-1, 4, lambda size, d: size == 11 and d == (4, 4)),
    ]
    if upper_only:
        # Only the case with twos confined to the eleven has this cap.
        tests = [(-1, 8, lambda size, d: size == 11 and min(d) == 2)]
    for sign, k, fn in tests:
        chosen = [(i, 0) for i in labels if fn(s.context_sizes[i[0]], i[1])]

        def slack(x, chosen=chosen, k=k, sign=sign):
            return sign * (total(gram[y, x] for y in chosen) - k * gram[None, x])

        def classify(order, degree, fn=fn):
            return "D" if fn(order[0], degree) else ""

        s.pos.append(slack(None))
        for i in labels:
            n, v = slack((i, 0)), slack((i, 1))
            s.pos.extend([n, v, 10 * n - 9 * v])
        if compact:
            continue
        for o, view in s.views.items():
            for d in degrees(view):
                if (o, d) > ((o[0], o[2], o[1]), d[::-1]):
                    continue
                w = joint_five_marks._weights(s, o, d, "D", {"D": k}, classify)["D"]
                joint_five_marks._positive(
                    s, o, d, [None if z is None else sign * z for z in w]
                )


def cover(p, upper=4):
    (a, b, c), target, edge, n = p
    if not target:
        for index, size in ((1, c), (2, b)):
            r, s, t = n[index]
            u, v, h = n[3 - index]
            outside = size - u - v - h
            # The common t positions cover at most t * upper outside positions.
            # Each outside position not covered that way needs BOTH a private
            # r and a private s contact. Private r and v positions also see
            # one another by maximality, consuming at least max(r,v) contacts.
            if outside > upper * t + min(upper * r - max(r, v), upper * s - max(s, u)):
                return False
    else:
        u, v, h = n[2]
        for x, r, s, t in ((b, n[1][0], u, v), (a, n[0][1], v, u)):
            # The root sees r unmarked opposite positions and s+h in C.
            # The x-1-r opposite unmarked nonneighbors need a witness in C.
            # The marked pair itself consumes h contacts in that budget.
            if x - 1 - r + h > upper * (s + h):
                return False
            # Each missing C member needs an opposite witness; the marked
            # partner, if adjacent, can witness exactly its t C contacts.
            if c - s - h - int(edge) * t > upper * r:
                return False
    return True


def domain():
    from joint_catalog import prune

    return prune({p for p in joint_screen.screened(2, 4) if cover(p)})


def base(*, matched=False):
    if matched:
        s = joint_six.common(domain(), 2, 4, None)
    else:
        s = joint_six.common(joint_screen.screened(2, 4), 2, 4, "full")
    n = len(s.ids)
    joint_triples_threshold.apply(s)
    joint_triples_witness.apply(s)
    joint_six.amplitude(s)
    joint_squares.apply(s)
    weights(s, compact=matched)
    if matched:
        import joint_triples_two
        import joint_two_cells

        joint_triples_two.apply(s)
        joint_two_cells.apply(s)
        direction_caps(s)
    if n != len(s.ids):
        raise ValueError("unmatched variable")
    s.dedup()
    return s


def direction_caps(s):
    """Multiply 5 or 11 minus the physical count of low directions by class moments."""
    gram, centre = joint_population.rows(s)
    labels = sorted({i for i, j in centre})
    for side, cap in enumerate((5, 5, 11)):

        def slack(x, side=side, cap=cap):
            return cap * gram[None, x] - total(
                d.count(2) * gram[((a, d), 0), x] for a, d in labels if a == side
            )

        s.pos.append(slack(None))
        for i in labels:
            n, t = slack((i, 0)), slack((i, 1))
            s.pos.extend([n, t, 10 * n - 9 * t])


def frames():
    """Alternative matched model with projected class and neighborhood Grams."""
    import index_joint
    import joint_neighbor_frame
    import joint_neighbor_projection
    import joint_neighbor_root
    import joint_spectral
    import joint_strength

    with index_joint.trace():
        s = base(matched=True)
    # Omit only these Gram blocks. Keep the underlying variables and all other rows.
    omit = {
        "../degree30/twice.py",
        "joint_triples_threshold.py",
        "joint_triples_witness.py",
    }
    s.blocks = [
        b for k, b in zip(s.blocks.origins, s.blocks, strict=True) if k[0] not in omit
    ]
    n = len(s.ids)
    joint_strength.projected(s, mode="flags")
    joint_spectral.population_projections(s, "full")
    joint_neighbor_root.apply(s, threshold=3, augment=False)
    joint_neighbor_frame.apply(s, threshold=3)
    joint_neighbor_projection.apply(s, threshold=3)
    if n != len(s.ids):
        raise ValueError("unmatched variable")
    s.dedup()
    return s
