"""Centered Gram of neighbor class counts and masses, no auxiliary variables."""

from collections import defaultdict

from joint_neighbors import matrix, neighbors
from joint_population import rows
from joint_quotient import clip
from unequal import Form


def centered(s, x, mode, gram):
    """Multiply the centered sum by the target size to clear denominators."""
    a = s.context_sizes[x]
    H = neighbors(s, x, mode)
    result = defaultdict(Form)
    for (i, j), value in H.items():
        result[i, j].add(value, a)

    def label(i):
        (y, d), k = i
        return (y, clip(mode, d)), k

    def degree(i):
        (y, d), _ = i
        if x == y:
            return 1
        return d[sorted({0, 1, 2} - {y}).index(x)]

    for (i, j), value in gram.items():
        if i is not None and j is not None:
            result[label(i), label(j)].add(value, -degree(i) * degree(j))
    return result


def columns(x, H, mode):
    keys = sorted({i for (i, k), j in H})
    last = {y: max(i for i in keys if i[0] == y) for y in range(3)}
    # Within x, all count columns sum to 1, all mass columns to 10
    # after summing over x. The latter is not constant across centers.
    # A non-x count total is a function of the center's full degree.
    return [
        (u, k)
        for u in keys
        for k in range(2)
        if u != last[u[0]] or k or (u[0] != x and mode != "full")
    ]


def apply(s, mode="full"):
    old = len(s.ids)
    gram, _ = rows(s, "full")
    for x, a in enumerate(s.context_sizes):
        if a in s.context_sizes[:x]:
            continue
        H = centered(s, x, mode, gram)
        keep = columns(x, H, mode)
        s.blocks.append(matrix(H, keep))
    if len(s.ids) != old:
        raise ValueError("Missing prior variables")
