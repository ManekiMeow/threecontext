"""Restrict a root's neighbor counts to integer compositions of its two degrees."""

from itertools import product
from joint_inventory import CLASSES, reverse
from joint_neighbors import table, neighbors
from unequal import total


def subvectors(caps, k):
    """Integer vectors of sum k bounded by caps."""
    if len(caps) == 1:
        if 0 <= k <= caps[0]:
            yield (k,)
        return
    for i in range(max(0, k - sum(caps[1:])), min(k, caps[0]) + 1):
        for v in subvectors(caps[1:], k - i):
            yield (i, *v)


def patterns(x, choices):
    """All possible class-count vectors at a root in physical context x."""
    a, b = sorted({0, 1, 2} - {x})
    out = set()
    for atom in choices:
        for n in (atom, reverse(atom)):
            for idx in range(4 * x, 4 * x + 4):
                if not n[idx]:
                    continue
                d, e = CLASSES[idx][1]
                for left, right in product(
                    subvectors(n[4 * a : 4 * a + 4], d), subvectors(n[4 * b : 4 * b + 4], e)
                ):
                    cols = {a: left, b: right, x: tuple(int(j == idx % 4) for j in range(4))}
                    out.add(cols[0] + cols[1] + cols[2])
    return sorted(out)


def tally(s, x, choices, H, G, weights):
    pats = patterns(x, choices)
    # The last count from each outside context is fixed by the degree of the root.
    ks = [j for j in range(12) if (j // 4 == x or j % 4 != 3) and any(p[j] for p in pats)]
    for alpha, beta in weights:
        weights_on_patterns = []
        for p in pats:
            w = s.var("degree_list", x, (alpha, beta), p)
            s.pos.append(w)
            weights_on_patterns.append(w)
        for h, i in enumerate(ks):
            u = CLASSES[i]
            for j in ks[h:]:
                v = CLASSES[j]
                if u[0] == v[0] == x and u != v:
                    continue
                lhs = alpha * H[(u, 0), (v, 0)] + beta * G[(u, x), (v, x)]
                rhs = total(
                    (p[i] * p[j]) * w
                    for p, w in zip(pats, weights_on_patterns, strict=True)
                    if p[i] and p[j]
                )
                s.eq.append(lhs - s.context_sizes[x] * rhs)


def apply(s, *, both=True):
    """Use after an inventory with all known conditional count restrictions."""
    choices = [k[1] for k in s.ids if k[0] == "inventory"]
    if s.context_sizes != (10, 10, 11) or not choices:
        raise ValueError("Requires joint_inventory at 31")
    G = table(s, "full")
    for x in (0, 2):
        H = neighbors(s, x, "full")
        weights = ((0, 1), (10, -9)) if both else ((1, 0),)
        tally(s, x, choices, H, G, weights)
