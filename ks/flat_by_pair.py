"""Necessary counts for four K4-free ONBs, flat separately on each transition.

Use d <= 24. All arithmetic is integral. Edges listed in order AB AC AD BC BD CD.
"""

from itertools import combinations, permutations, product
from math import isqrt

vertices = range(4)
edges = tuple(combinations(vertices, 2))
faces = tuple(combinations(vertices, 3))
actions = [
    tuple(edges.index(tuple(sorted((p[i], p[j])))) for i, j in edges)
    for p in permutations(vertices)
]


def viable(values):
    if any(tuple(values[i] for i in p) < values for p in actions):
        return False

    degree = [[0] * 4 for _ in vertices]
    for (a, b), k in zip(edges, values):
        degree[a][b] = degree[b][a] = k
    for row in degree:
        # Corollary 1.5, Theorem 1.2 and Section 5.17
        if sum(row) > 2 * 24 - 7:
            return False
        if 9 in row and sum(v >= 14 for v in row) != 2:
            return False

    # h[a,b,c] counts common neighbours of an ab edge in basis c.
    possible = {}
    for a, b in edges:
        c, d = sorted(set(vertices) - {a, b})
        t = degree[a][b]
        u, v = degree[a][c], degree[b][c]
        p, q = degree[a][d], degree[b][d]
        # h^2*t >= u*v and j^2*t >= p*q by expansion of the edge.
        pairs = []
        for h in range(1 + isqrt((u * v - 1) // t), min(u, v) + 1):
            for j in range(1 + isqrt((p * q - 1) // t), min(p, q) + 1):
                # Residual squared norms have numerators A,B.
                A = u * p - h * p - j * u
                B = v * q - h * q - j * v
                if A >= 0 and B >= 0 and t * A * B >= u * p * v * q:
                    pairs.append({c: h, d: j})
        if not pairs:
            return False
        possible[a, b] = pairs

    while True:
        maximum = {
            (a, b, c): max(row[c] for row in possible[a, b])
            for a, b in edges
            for c in vertices
            if c not in (a, b)
        }
        changed = False
        for face in faces:
            sides = tuple(combinations(face, 2))
            # The counts of triangles per dimension must agree at the three sides.
            lower, upper = 0, 24**2
            for a, b in sides:
                (c,) = set(face) - {a, b}
                counts = [degree[a][b] * row[c] for row in possible[a, b]]
                lower, upper = max(lower, min(counts)), min(upper, max(counts))
            if lower > upper:
                return False
            # Every edge is in a triangle on this face. In the fourth basis w,
            # the three supports have union of size at most 24 and no triple point.
            (w,) = set(vertices) - set(face)
            need = sum(degree[w]) - 24
            for e in sides:
                bound = need - sum(maximum[a, b, w] for a, b in sides if (a, b) != e)
                keep = [row for row in possible[e] if row[w] >= bound]
                if not keep:
                    return False
                if len(keep) < len(possible[e]):
                    changed = True
                    possible[e] = keep
        if not changed:
            return True


if __name__ == "__main__":
    # Corollary 1.5 gives k <= d - 8 <= 16, and the 1/3 cap gives k >= 9.
    survivors = [
        k for k in product(range(9, 17), repeat=6) if k[0] == min(k) and viable(k)
    ]
    print(survivors)
    assert survivors == [(12, 12, 12, 12, 12, 12), (12, 13, 13, 13, 13, 12)]
