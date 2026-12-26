"""Linear four-cycle cancellation tests. Call after wedges.apply with same mode."""

from collections import defaultdict

from coupled import pair_names
from model import Form, total
from wedges import matrix, name


def apply(s, mode="five", boundary=False):
    old = len(s.ids)
    deg = sorted({p.degree() for p in s.rows(0)})
    labels = sorted({name(d, mode) for d in deg})
    F, Y, E, H, M, P = [defaultdict(Form) for _ in range(6)]
    present = set()
    for p in s.rows(1):
        if not p.edges:
            continue
        d, e = p.degree(), p.degree(1)
        key = tuple(sorted((d, e)))
        F[name(d, mode)].add(s.var("four", "edge4", key), 10)
        present.add((e, name(d, mode)))
    for p in s.rows(0):
        m = p.counts[1][2]
        if not m:
            continue
        a, b = [name(p.degree(i), mode) for i in [0, 1]]
        label, flip = pair_names(p, 0)
        Y[a, b].add(s.var("four", "norm", (0, label), int(flip)))
        if m == 1:
            continue
        u, w = p.projections[0, 1, 3], p.projections[1, 1, 3]
        ix = p.cell(1, 3)
        E[a, b].add(p.g[u][u])
        H[a, b].add(p.g[u][ix])
        M[a, b].add(p.g[ix][ix])
        P[a, b].add(p.g[u][w])
    h, l = (95, 144) if boundary else (1, 1)
    lo, den = (10, 33) if boundary else (5, 66)
    for a in labels:
        for b in labels:
            if b < a:
                continue
            u = total(
                matrix(s, d, a, b, False) for d in deg if (d, a) in present and (d, b) in present
            )
            if a == b:
                u = u - F[a]
            # z=twice the sum of Z-Y, averaged over ten first vertices.
            z = 2 * u - 18 * Y[a, b]
            if not E[a, b]:
                continue
            g = E[a, b] + E[b, a]
            for k in [1, -1]:
                s.pos.append(81 * h * (g + 2 * k * P[a, b]) - 10 * l * z)
            for k in [3, 4, 5]:
                loss = k * k * g - 2 * k * (H[a, b] + H[b, a]) + 2 * M[a, b]
                s.pos.append(9 * h * den * loss - lo * l * k * k * z)
    assert len(s.ids) == old
