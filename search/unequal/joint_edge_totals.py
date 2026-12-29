"""Retain the three edge totals in the root probability and projection moments."""

from collections import defaultdict

from joint_covariance import moment
from joint_spectral import root
from unequal import Form

DIRECTIONS = ((0, 1), (0, 2), (1, 2))
NAMES = ("r", "t", "second", "m", "other_m", "w", "other_w")


def _moments(s, o, d):
    a, b, c = o
    base = []
    for name in NAMES:
        if name.startswith("other_"):
            base.append(root(s, (a, c, b), d[::-1], name[6:]))
        else:
            base.append(root(s, o, d, name))
    return base


def _pairs(s, o, d, home):
    """Mark i in local context 0 and j in home. Exclude j=i here."""
    a, b, c = o
    view = (a, c, b) if home == 2 else o
    sides = (2, 1) if home == 2 else (1, 2)
    for p in s.views[view].rows(int(bool(home)), d[::-1] if home == 2 else d):
        vals = [p.r, p.g[1][1], moment(s, view, p)]
        vals.extend(p.inner([0], p.neighbours(y)) for y in sides)
        for k, side in enumerate(sides, 1):
            if k == home:
                vals.append(None)
            else:
                col = p.proj(0, side)
                vals.append(p.inner(col, col))
        yield p.degree(1), vals


def _collect(s, o, d):
    """Both ways of computing each edge-total times root mark."""
    base = _moments(s, o, d)
    data = defaultdict(Form)
    for home in range(3):
        partners = o[home] - int(home == 0)
        others = sorted({0, 1, 2} - {home})
        for degree, vals in _pairs(s, o, d, home):
            for target, k in zip(others, degree, strict=True):
                for i, val in enumerate(vals):
                    if val is not None:
                        data[home, target, i].add(val, partners * k)
    # Restore the omitted partner i in the root context.
    for target, k in enumerate(d, 1):
        for i, val in enumerate(base):
            data[0, target, i].add(val, k)
    edges = {}
    equations = []
    for x, y in DIRECTIONS:
        out = []
        for i in range(len(base)):
            # w towards k is visible only with the partner outside context k.
            hidden = i - 4 if i >= 5 else -1
            if hidden not in (x, y):
                equations.append(data[x, y, i] - data[y, x, i])
            out.append(data[y, x, i] if hidden == x else data[x, y, i])
        edges[x, y] = out
    return base, edges, equations


def _positive(s, o, d, values):
    r, t, h, m, n, u, v = values
    w = t - u - v
    s.blocks.extend(
        [
            [[r, t], [t, h]],
            [[m, t], [t, u]],
            [[n, t], [t, v]],
            [[10 * r - m - n, t], [t, w]],
        ]
    )
    s.pos.append(10 * t - 9 * h)
    for k, z in ((d[0], u), (d[1], v), (sum(o[1:]) - 9 - sum(d), w)):
        s.pos.append(10 * k * z - 9 * h)


def _condition(s, o, d, base, edges, atoms, mode):
    # Local A is the first ten or the eleven. u=AB-30 in physical order.
    labels = ((1, 2), (0, 1), (0, 2)) if o[0] == 11 else DIRECTIONS
    probes = [(2, 1, 1), (1, 0, 0)]
    if mode == "full":
        probes.extend(((0, 1, 0), (0, 0, 1), (0, 1, 1)))
    for coeff in probes:
        support = [sum(x * y for x, y in zip(coef, coeff, strict=True)) for coef in atoms]
        lo, hi = min(support), max(support)
        rows = [Form() for _ in base]
        for k, label in zip(coeff, labels, strict=True):
            for row, mark in zip(rows, edges[label], strict=True):
                row.add(mark, k)
        if lo == hi:
            s.eq.extend(x - lo * y for x, y in zip(rows, base, strict=True))
            continue
        _positive(s, o, d, [x - lo * y for x, y in zip(rows, base, strict=True)])
        _positive(s, o, d, [hi * y - x for x, y in zip(rows, base, strict=True)])


def apply(s, mode="balance"):
    """Use after joint_covariance.apply. The optional range tests need joint_inventory.apply."""
    if mode not in ("balance", "range", "full"):
        raise ValueError(mode)
    old = len(s.ids)
    atoms = set()
    if mode != "balance":
        for key in s.ids:
            if key[0] == "inventory":
                n = key[1]
                u, v, w = 30 + n[2] + n[3], 33 + n[10] + n[11], 33 + n[9] + n[11]
                atoms.update(((u, v, w), (u, w, v)))
        if not atoms or s.context_sizes != (10, 10, 11):
            raise ValueError("Requires joint_inventory.apply")
    for o, v in s.views.items():
        if o[1] > o[2]:
            continue
        for d in sorted({p.degree() for p in v.rows(0)}):
            base, edges, equations = _collect(s, o, d)
            s.eq.extend(equations)
            if atoms:
                _condition(s, o, d, base, edges, atoms, mode)
    if len(s.ids) != old:
        raise ValueError("Missing second moments. Use after joint_covariance.apply.")
