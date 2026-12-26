"""Gram matrices of incidence sums and projected events at one target context."""

from collections import defaultdict
from model import Form


def partition(d):
    # Source labels have the degree towards the target in the second position.
    # For target labels this means the degree towards B.
    if min(d) <= 2:
        return 0 if d[1] <= 2 else 1
    if d == (3, 3):
        return 2
    return 3 if d[1] >= 4 else 4


def apply(s, part=partition, counts=True, project=True):
    """Append PSD conditions, without any new variables.

    Order contexts A,B,C. For i in A or B and target z in C use
    H_iz = [i~z], X_iz = 10<f_i,f_z>, t_z = 10 p_z. Sum over target z
    and average over orders of contexts. For each source degree class,
    use the vectors (H_iz sqrt(t_z))_z, (X_iz/sqrt(t_z))_z summed over
    all i of that class. For each target class use its part of (sqrt(t_z))_z.
    A second block uses incidence counts and class indicators without weights.
    """
    if s.context_sizes != (10, 10, 10) or not s.rename_contexts:
        raise ValueError("Requires symmetric (10,10,10) moment tables")
    classes = sorted({part(p.degree()) for p in s.rows(0)})
    W, U = defaultdict(Form), defaultdict(Form)
    for p in s.rows(0):
        q = part(p.degree())
        W[(2, q, 0), (2, q, 0)].add(p.g[1][1])
        U[(2, q, 0), (2, q, 0)].add(p.r)

    # Diagonal i=j and products against the target labels.
    for p in s.rows(1):
        if not p.edges:
            continue
        d, q = p.degree()[::-1], p.degree(1)
        for a in (0, 1):
            i = part(d)
            f = (2, part(q if a == 0 else q[::-1]), 0)
            v, w = (a, i, 0), (a, i, 1)
            t, x = p.g[2][2], p.g[1][2]
            for l, r in [(v, v), (v, f)]:
                W[l, r].add(t, 10)
                U[l, r].add(p.r, 10)
            for l, r in [(v, w), (w, v), (w, f)]:
                W[l, r].add(x, 10)
            W[w, w].add(s.energy[p.counts], 10)

    # Ordered distinct i,j. Common targets give all four products.
    for dest in (0, 1):
        factor = 9 + dest
        for p in s.rows(dest):
            m = p.counts[2][2]
            if not m:
                continue
            c = p.cell(2, 3)
            u, v = (p.projections[j, 2, 3] for j in (0, 1))
            i, j = part(p.degree()), part(p.degree(1))
            for a in range(2 - dest):
                x, y = (a, i, 0), (a + dest, j, 0)
                U[x, y].add(p.r, factor * m)
                W[x, y].add(p.g[c][c], factor)
                W[x, (a + dest, j, 1)].add(p.g[2][c], factor)
                W[(a, i, 1), y].add(p.g[1][c], factor)
                W[(a, i, 1), (a + dest, j, 1)].add(p.g[u][v], factor)

    def put(g, kinds):
        indices = [(a, i, k) for a in (0, 1) for i in classes for k in kinds]
        indices += [(2, i, 0) for i in classes]

        # Symmetrize explicitly. The opposite entries coincide on true data.
        def entry(l, r):
            return g[l, r] if l <= r else g[r, l]

        s.blocks.append([[entry(l, r) for r in indices] for l in indices])

    if project:
        put(W, (0, 1))
    if counts:
        put(U, (0,))
