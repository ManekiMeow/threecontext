"""Root probabilities and projection moments weighted by the number of degree fives.

See JOINT_FIVE_MARKS.md. Apply only to the corresponding directional test,
after both root and marked-pair second moments have been installed.
"""

from math import lcm

from joint_edge_totals import _collect, _moments, _pairs
from joint_five import CASES, families
from joint_screen import SHAPE, upper
from profiles import cap
from unequal import Form


def _weights(s, o, d, case, fixed, classify=families):
    """Return seven marks times N_g minus the threshold, or None if unavailable."""
    base = _moments(s, o, d)
    hit = classify(o, d)
    # The partner drawn from the root context excludes the root itself.
    out = {g: [(int(g in hit) - fixed.get(g, 1)) * z for z in base] for g in case}
    for home in range(3):
        order = (o[home],) + o[:home] + o[home + 1 :]
        partners = o[home] - int(home == 0)
        for degree, marks in _pairs(s, o, d, home):
            for g in classify(order, degree):
                if g not in out:
                    continue
                vals = out[g]
                for j, mark in enumerate(marks):
                    if mark is None:
                        vals[j] = None
                    elif vals[j] is not None:
                        vals[j].add(mark, partners)
    return out


def _positive(s, o, d, values):
    """Impose the conditions for weight N_g - 1, nonnegative by case hypothesis."""
    r, t, h, m, n, u, v = values
    _, b, c = o
    actual = s.context_sizes == SHAPE
    p, q = (upper(o, d) if actual else cap(o[1:], d)).as_integer_ratio()
    s.blocks.append([[r, t], [t, h]])
    s.pos.extend([p * r - q * t, p * t - q * h])
    if actual and o[0] == 10:
        floor = 9000 * t - 2431 * r
        s.pos.extend([floor, p * floor - q * (9000 * h - 2431 * t)])

    left = t
    hidden = []
    for side, (mass, z) in enumerate(((m, u), (n, v))):
        k = d[side]
        size = o[side + 1]
        s.pos.extend([10 * k * r - 9 * mass, 9 * mass - 10 * max(0, k + 9 - size) * r])
        if actual and size == 10:
            missing = o[2 - side] - d[1 - side]
            s.pos.append(5 * max(1, missing - 1) * r - 9 * t - 3 * mass)
        if z is None:
            hidden.append((mass, min(9, k)))
        else:
            s.blocks.append([[mass, t], [t, z]])
            s.pos.append(10 * min(9, k) * z - 9 * h)
            left = left - z

    # Keep one vector for the root projected onto all remaining sectors.
    hidden.append((10 * r - m - n, min(9, b + c - 9 - sum(d))))
    gram = []
    for i, (mass, _) in enumerate(hidden):
        gram.append([mass if i == j else Form() for j in range(len(hidden))] + [t])
    gram.append([t] * len(hidden) + [left])
    s.blocks.append(gram)
    # Sum 9h <= 10 k_i z_i, divided by k_i, across the remaining sectors.
    ks = [k for _, k in hidden]
    scale = lcm(*ks)
    s.pos.append(10 * scale * left - (9 * sum(scale // k for k in ks)) * h)


def _fixed_edges(s, o, d, pair, count):
    base, products, _ = _collect(s, o, d)
    s.eq.extend(x - count * y for x, y in zip(products[pair], base, strict=True))


def apply(s, case, fixed=None, edges=None):
    """Append rows only. A case requires the occurrence of each named family."""
    fixed = {} if fixed is None else fixed
    if s.context_sizes != SHAPE or case not in ("34", *CASES):
        raise ValueError((s.context_sizes, case))
    if case == "34":
        if fixed or edges is not None:
            raise ValueError("the 3–4 control has no counts fixed")
        return
    if any(
        g not in set(case) or type(k) is not int or not 1 <= k <= (11 if g == "X" else 20)
        for g, k in fixed.items()
    ):
        raise ValueError(fixed)
    if edges is not None and (type(edges) is not int or not 30 <= edges <= 50):
        raise ValueError(edges)
    old = len(s.ids)
    for o, view in s.views.items():
        for d in sorted({p.degree() for p in view.rows(0)}):
            if (o, d) > ((o[0], o[2], o[1]), d[::-1]):
                continue
            for g, marks in _weights(s, o, d, case, fixed).items():
                if g in fixed:
                    s.eq.extend(x for x in marks if x is not None)
                else:
                    _positive(s, o, d, marks)
            if edges is not None:
                _fixed_edges(s, o, d, tuple(i for i, size in enumerate(o) if size == 10), edges)
    if len(s.ids) != old:
        raise ValueError("missing root or pair moments")
