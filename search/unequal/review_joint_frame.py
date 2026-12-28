"""One slot Gram for both projected lists, with state and frame terms removed.

The input includes joint_simplex_energy and joint rectangle covariance.
See JOINT_REVIEW_FRAME.md.
"""

from copy import copy

import joint_simplex
import joint_simplex_energy
from joint_covariance import moment
from joint_density import key
from joint_spectral import bounds, degrees, root
from unequal import total


def apply(s, base=None):
    """Use the returned joint_simplex blocks, or reconstruct their labels."""
    n = len(s.ids)
    aux = copy(s)
    aux.eq, aux.pos, aux.blocks, aux.ids = [], [], [], s.ids.copy()
    if base is None:
        base = joint_simplex.apply(aux)
    high = bounds(s.context_sizes)[0]
    out = {}
    for o, v in s.views.items():
        a, b, c = o
        rev = s.views[b, a, c]
        for d in degrees(v):
            m = d[0]
            if m == 1:
                continue
            T, A, _ = s.incidence_parts[o, d]
            edge = [p for p in v.rows(1, d) if p.edges]
            H = [
                b * total(moment(aux, o, p, True) for p in edge),
                aux.var("rect_mix", o, d),
                b * total(aux.var("path_edge", key(v, p)) for p in edge),
            ]
            state = [
                m * g - root(aux, o, d, k) for g, k in zip(H, ["mass2", "y", "second"], strict=True)
            ]
            Ex = b * total(
                rev.energy[p.counts] for p in rev.rows(1) if p.edges and p.degree(1) == d
            )
            _, _, E, D, _ = joint_simplex_energy.table(aux, o, d, base, Ex)
            single = []
            for side in (0, 1):
                groups = [g for g in E if isinstance(g, tuple) and g[0] == side]
                if not side:
                    groups.append("x")
                single.append(
                    [
                        10 * total(E[g] for g in groups),
                        10 * m * total(D[g] for g in groups),
                        10 * m * aux.var("simplex_energy", o, d, side, "Z"),
                    ]
                )

            def entry(x, y, m=m, T=T, A=A, single=single, state=state):
                if x > y:
                    x, y = y, x
                k, i = divmod(x, 2)
                l, j = divmod(y, 2)
                u, v = 1 + 2 * i, 1 + 2 * j
                if l == 0:
                    g = (m - 1) * T[u][v]
                elif k == 1 and l == 2:
                    g = -1 * A[u][v + 4]
                else:
                    g = single[l - 1][i + j] - (A[u][v] if l == 1 else T[u + 4][v + 4])
                return g - state[i + j]

            G = [[entry(i, j) for j in range(6)] for i in range(6)]
            F = [[(high * (i // 2 == j // 2) - 20) * G[i][j] for j in range(6)] for i in range(6)]
            s.blocks.extend([G, F])
            out[o, d] = G, F
    if n != len(aux.ids) or n != len(s.ids):
        raise ValueError("Install incidence, pair, rectangle and simplex moments first")
    return out
