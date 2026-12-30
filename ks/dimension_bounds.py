"""Small integer certificates for the dimension bounds in dimension_bounds.md.

The inputs use the same graph convention as route_b_examples.py.
No external packages or floating-point solvers are required.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, ceil
from pathlib import Path
import json

from route_b_examples import (
    graph8,
    graph16,
    check_colouring,
    FRACTIONAL,
    INTEGRAL,
    INTEGRAL16,
)

ROOT = Path(__file__).parent

# Each three-character string is one group. In the first sum each line is
# weight, kind, left, right. The second sum can have an extra clique of probes.
# A means P_v R_C, B means R_C R_D. See the two identities in the note.
FIRST = """
1 A 022 012033103111
1 A 022 011023110133
1 A 100 012033103111
1 A 100 011023110133
2 A 003 002010033102111
1 A 123 011020112120133
1 A 112 002033102111123
1 A 031 001020120132
1 A 031 002030102121
1 A 131 001020120132
1 A 131 002030102121
1 B 002011020033102111120133 003022031100123131
1 B 002011020033102111120133 003011020112120133
1 B 003022030100123132 010012031110112131
1 B 001003022100121123 010023031103112131
"""

SECOND = """
1 A 003 002010033102111
1 A 112 002033102111123
1 B 001003021023101103121123 003012021030101110123132
1 B 001003023103112121 002011020033102111120133
1 B 003012030110112132 010022031100123131
1 A 022 012033103111 023
1 A 022 011023110133 103
1 A 100 012033103111 023
1 A 100 011023110133 103
1 A 031 001020120132 121
1 A 031 002030102121 001
1 A 131 001020120132 121
1 A 131 002030102121 001
1 B 002011020033102111120133 003022031100123131 001023103121
1 B 001003022100121123 010023031103112131 012030110132
"""

# The first row is a partial clique W. The others have size eight.
SPAN8 = """
001 003 023 103 121 123
001 003 020 022 100 112 120 132
002 010 022 030 100 102 121 123
002 011 020 033 102 111 120 133
003 011 023 031 110 112 131 133
010 012 030 032 110 112 130 132
010 012 031 033 103 111 123 131
"""

SPAN16 = """
000 020 031 111 230 311
000 001 020 021 200 201 220 221
000 111 120 131 200 301 320 321
000 011 031 130 201 220 221 310
010 011 030 031 210 211 230 231
001 010 100 131 221 230 311 320
030 031 110 121 211 230 301 310
100 101 120 121 300 301 320 321
021 101 110 130 221 300 301 320
"""


def check_clique(adj, vertices):
    assert vertices and set(vertices) <= adj.keys()
    assert len(set(vertices)) == len(vertices)
    assert all(v not in adj[u] for u, v in combinations(vertices, 2))


def inconsistent(adj, cliques):
    """Integer row elimination for the Gram equations of a common state."""
    for C in cliques:
        check_clique(adj, C)
    # If i is orthogonal to the entire first span, P_i psi vanishes.
    W = set(cliques[0])
    support = W.union(*(adj[i] for i in W))
    sets = [set(C) & support for C in cliques]
    labels = sorted(set.union(*sets))
    pairs = [(i, j) for i in labels for j in labels if i == j or i < j and j in adj[i]]
    idx = {p: t + 1 for t, p in enumerate(pairs)}  # 0 is the constant column.
    basis = {}
    for C in sets:
        for i in [None] + labels:
            if i is None:
                row = {idx[j, j]: 1 for j in C}
                row[0] = -1
            elif i not in C:
                row = {idx[tuple(sorted((i, j)))]: 1 for j in C & adj[i]}
                row[idx[i, i]] = -1
            else:
                continue
            while row:
                p = max(row)
                if p == 0:
                    return True
                if p not in basis:
                    basis[p] = row
                    break
                a = basis[p]
                row = {
                    j: row.get(j, 0) * a[p] - row[p] * a.get(j, 0)
                    for j in row.keys() | a.keys()
                }
                scale = gcd(*row.values())
                row = {j: v // scale for j, v in row.items() if v}
    return False


def span_bound(adj, data):
    cliques = [line.split() for line in data.strip().splitlines()]
    assert inconsistent(adj, cliques)
    return Fraction(sum(map(len, cliques)), len(cliques) - 1)


def trace_sum(adj, data):
    """Expand normalized real traces as an integer polynomial of degree <= 3."""
    result = Counter()
    ordinary, probed = Counter(), Counter()

    def parse(text):
        assert len(text) % 3 == 0
        C = tuple(sorted(text[i : i + 3] for i in range(0, len(text), 3)))
        check_clique(adj, C)
        return C

    # In a factor, None denotes the identity.
    def residual(C):
        return [(None, 1)] + [(v, -1) for v in C]

    for line in data.strip().splitlines():
        weight, kind, a, b, *probes = line.split()
        w = int(weight)
        A, B = parse(a), parse(b)
        assert w > 0 and kind in ("A", "B") and len(probes) <= 1
        assert kind == "B" or len(A) == 1
        left = residual(A) if kind == "B" else [(A[0], 1)]
        right = residual(B)
        last = [(v, 1) for v in parse(probes[0])] if probes else [(None, 1)]
        tally = probed if probes else ordinary
        tally[kind, A, B] += w
        for (u, s), (v, t), (z, h) in product(left, right, last):
            word = tuple(sorted({u, v, z} - {None}))
            if any(y not in adj[x] for x, y in combinations(word, 2)):
                continue
            # Repeated letters collapse by cyclicity. At length three,
            # cyclic rotations and reversal give every permutation.
            key = "t" if not word else "one" if len(word) == 1 else word
            result[key] += w * s * t * h
    return {k: v for k, v in result.items() if v}, ordinary, probed


def check_trace8(adj):
    first, terms, none = trace_sum(adj, FIRST)
    second, other, probes = trace_sum(adj, SECOND)
    assert first == {"t": 4, "one": -36} and not none
    assert second == {"t": 3, "one": -28}
    assert sum(other.values()) == 5 and len(probes) == 10
    assert all(k == 1 and terms[key] >= k for key, k in probes.items())
    assert Counter(kind for kind, a, b in probes) == {"A": 8, "B": 2}
    assert sorted(max(len(a), len(b)) for kind, a, b in probes if kind == "B") == [6, 8]
    print("Graph 8: 4t - 36 and 3t - 28. All pair and triple coefficients cancel.")


def check_skeleton():
    data = json.loads((ROOT / "skeleton_d6_certificate.json").read_text())
    adj = {i: set() for i in range(24)}
    for u, v in data["edges"]:
        adj[u].add(v)
        adj[v].add(u)
    for vertices in adj.values():
        colour = {}
        for v in vertices:
            if v in colour:
                continue
            colour[v] = 0
            todo = [v]
            while todo:
                u = todo.pop()
                for w in adj[u] & vertices:
                    if w not in colour:
                        colour[w] = 1 - colour[u]
                        todo.append(w)
                    assert colour[w] != colour[u]
    check_clique(adj, [0, 1, 10, 11, 12, 13, 22, 23])
    classes = [
        (0, 6, 20),
        (1, 7, 21),
        (2, 10, 16),
        (3, 11, 17),
        (4, 14, 22),
        (5, 15, 23),
        (12, 8, 18),
        (13, 9, 19),
    ]
    assert sorted(sum(classes, ())) == list(range(24))
    assert all(b in adj[a] for T in classes for a, b in combinations(T, 2))
    print("Historical size-six skeleton: an eight-clique and an eight-colouring.")


def weighted_system(record, part):
    """Fixed neighbourhood entries and orbit numbers for free entries.

    The row of the Gram matrix corresponding to the state is index 0.
    Ordering the vertices and orbit representatives makes the data portable.
    """
    p = record["p"]

    def edge(v, w):
        (i, x), (j, y) = sorted((v, w))
        return i != j and (y - x) % p in record["sets"][str(i) + str(j)]

    neighbours = [(i, x) for i in range(4) for x in range(p) if edge((i, x), (part, 0))]
    index = {v: k + 1 for k, v in enumerate(neighbours)}
    scalars = sorted({pow(x, 4, p) for x in range(1, p)})
    free = {}
    for u, v in combinations(neighbours, 2):
        if not edge(u, v):
            i, j = index[u], index[v]
            rep = min(
                tuple(sorted((index[u[0], u[1] * a % p], index[v[0], v[1] * a % p])))
                for a in scalars
            )
            free[i, j] = rep
    return neighbours, free


def weighted_bound(p):
    from route_b_exact import positive

    record = json.loads((ROOT / f"unrealizable_p{p}.json").read_text())
    assert record["p"] == p
    data = json.loads((ROOT / "dimension_weights.json").read_text())[str(p)]
    k, b, a, entries = (data[key] for key in ("part", "bound", "weights", "free"))
    assert len(a) == 4 and a[k] == 0 and min(a) >= 0 and sum(a) > b > 0
    N, free = weighted_system(record, k)
    values = dict(zip(sorted(set(free.values())), entries, strict=True))
    M = [[0] * (len(N) + 1) for _ in range(len(N) + 1)]
    M[0][0] = b
    for i, (part, x) in enumerate(N, 1):
        M[i][i] = a[part]
        M[0][i] = M[i][0] = -a[part]
    for (i, j), rep in free.items():
        M[i][j] = M[j][i] = values[rep]
    positive(M)
    lower = p * (2 - Fraction(b, sum(a)))
    print(f"Size {p}: D/r >= {lower}. For r=1, D >= {ceil(lower)}.")
    return lower


def mixed_parameters(size):
    """Integer weights on internal cliques as well as covers."""
    if size == 8:
        adj, parts = graph8()
        C = [s.split() for s in SPAN8.strip().splitlines()[1:]]
        return adj, sorted(parts[1]), list(zip([2, 2, 2, 2, 1, 2], C, strict=True))
    assert size == 16
    adj, parts = graph16()
    C = [s.split() for s in SPAN16.strip().splitlines()[1:]]
    C.insert(1, "000 020 031 111 210 230 231 311".split())
    return adj, sorted(parts[3]), [(1, c) for c in C]


def mixed_bound(size):
    """Check all neighbourhoods of one part using the weighted formula."""
    from route_b_exact import positive

    adj, W, cliques = mixed_parameters(size)
    check_clique(adj, W)
    assert len(W) == 8
    for weight, C in cliques:
        check_clique(adj, C)
        assert weight > 0 and len(C) == 8
    data = json.loads((ROOT / "dimension_weights.json").read_text())[str(size)]
    scale = data["scale"]
    assert type(scale) is int and scale > 0
    M = scale * sum(t for t, C in cliques)
    weights = {v: scale * sum(t for t, C in cliques if v in C) for v in adj}
    total = 0
    for u in W:
        # Unweighted vertices contribute zero and need no row.
        N = sorted(v for v in adj[u] if weights[v])
        Q = [[0] * (len(N) + 1) for _ in range(len(N) + 1)]
        b, *free = data["tests"][u]
        Q[0][0] = b
        for i, v in enumerate(N, 1):
            Q[i][i] = weights[v]
            Q[0][i] = Q[i][0] = -weights[v]
        positions = [
            (i + 1, j + 1)
            for i, j in combinations(range(len(N)), 2)
            if N[j] not in adj[N[i]]
        ]
        for (i, j), val in zip(positions, free, strict=True):
            Q[i][j] = Q[j][i] = val
        positive(Q)
        total += weights[u] + b
    lower = 16 - Fraction(total, M)
    print(
        f"Route B size {size}: D/r >= {lower}. With r={size//8}, D >= {ceil(size//8*lower)}."
    )
    return lower


def check_local_97():
    """Exact Gram matrices attaining all full-clique scores at p=97."""
    from route_b_exact import positive

    rec = json.loads((ROOT / "cayley4_candidate_p97.json").read_text())
    assert rec["p"] == 97

    def edge(v, w):
        (i, x), (j, y) = sorted((v, w))
        return i != j and (y - x) % 97 in rec["sets"][str(i) + str(j)]

    # Orbit entries in order of (first part, second part, y/x modulo 97).
    values = [
        [2, 3, 3, 2, 2, 3, 2, 3, 0, 4, 2, 4, 3, 1, 2],
        [3, 4, 2, 0, 3, 2, 3, 4, 1, 2, 2, 3, 3, 2, 2],
        [2, 4, 3, 1, 2, 2, 2, 3, 2, 3, 3, 4, 2, 0, 3],
        [2, 3, 3, 2, 2, 3, 2, 3, 0, 4, 2, 4, 3, 1, 2],
    ]
    for k in range(4):
        N = [(i, x) for i in range(4) for x in range(97) if edge((i, x), (k, 0))]
        assert sorted(Counter(i for i, x in N).values()) == [24] * 3
        assert all(x for i, x in N)
        pairs = {}
        for u, v in combinations(range(72), 2):
            (i, x), (j, y) = N[u], N[v]
            if edge(N[u], N[v]):
                pairs[u, v] = (i, j, y * pow(x, -1, 97) % 97)
        by_orbit = dict(zip(sorted(set(pairs.values())), values[k], strict=True))
        M = [[12 * int(i == j) for j in range(72)] for i in range(72)]
        for (u, v), key in pairs.items():
            M[u][v] = M[v][u] = by_orbit[key]
        for row in M:
            assert [sum(row[j : j + 24]) for j in (0, 24, 48)] == [12] * 3
        # The two differences of block sums are in the kernel.
        # Removing one coordinate in each of two blocks leaves a complement.
        keep = [i for i in range(72) if i not in (47, 71)]
        positive([[M[i][j] for j in keep] for i in keep])
        if k == 0:
            # Refute the constant off-diagonal choice. The three symbols
            # encode -1, 0, 1 respectively in sorted neighbour order.
            witness = "+--0+0++-+0-+0-+--0-0++----+-+--+00-+00-++-+-+++0---0+++-++00--+---0+++0"
            z = ["-0+".index(c) - 1 for c in witness]
            assert len(z) == 72
            assert (
                5 * sum(t * t for t in z) + 2 * sum(z[i] * z[j] for i, j in pairs) == -4
            )
    print("Size 97: every full-clique score is locally attainable at each root.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    check_skeleton()
    check_local_97()
    assert ceil(mixed_bound(8)) == 10
    assert ceil(2 * mixed_bound(16)) == 18
    assert ceil(weighted_bound(41)) == 45
    assert ceil(weighted_bound(137)) == 155
    A, _ = graph8()
    B, _ = graph16()
    assert span_bound(A, SPAN8) == 9
    assert span_bound(B, SPAN16) == Fraction(35, 4)
    print("Span bounds on D/r: 9 and 35/4.")
    check_trace8(A)
    check_colouring(
        A, 1, (3, "000 013 032 113 122 130", "003 123"), FRACTIONAL, INTEGRAL
    )
    check_colouring(B, 2, (4, "330 331", "000 031 221 230 301 320"), None, INTEGRAL16)
    print("Matching integer upper bounds: 10 and 18.")
