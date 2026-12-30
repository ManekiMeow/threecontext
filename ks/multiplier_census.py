"""Check the multiplier support list and its exact rank obstructions.

Input is the complete list from multiplier_enumerate.cpp. Without an
argument, use the saved list. Standard Python, assertions enabled.
"""

from collections import Counter
from itertools import permutations
from math import isqrt
from operator import mul
from pathlib import Path
import sys

from multiplier_catalog import ROOT, PAIRS, census, graph
from multiplier_cycles import read_tests, verify as check_cycles
from multiplier_triples import verify as check_triples
from multiplier_aggregate import check_graph, load, verify as check_aggregate


def decode(row):
    e, p, g, *masks = row
    assert len(masks) == 6 and (p - 1) % e == 0
    assert len({pow(g, k, p) for k in range(p - 1)}) == p - 1
    classes = [{pow(g, x, p) for x in range(i, p - 1, e)} for i in range(e)] + [{0}]
    sets = {
        (a, b): set().union(*(s for i, s in enumerate(classes) if (m >> i) & 1))
        for (a, b), m in zip(PAIRS, masks)
    }
    sets.update({(b, a): {-x % p for x in v} for (a, b), v in sets.copy().items()})
    return sets


def signature(data):
    """Match an input graph to the lexicographically least tuple of masks."""
    p, e = data["p"], data["e"]
    g = next(t for t in range(2, p) if len({pow(t, i, p) for i in range(p - 1)}) == p - 1)
    sets = {tuple(map(int, k)): set(v) for k, v in data["sets"].items()}
    assert set(sets) == set(PAIRS)
    sets.update({(b, a): {-x % p for x in v} for (a, b), v in sets.copy().items()})

    def mask(s, shift):
        return sum(1 << ((k + shift) % e) for k in range(e) if pow(g, k, p) in s) + (
            int(0 in s) << e
        )

    raw = (e, p, g, *(mask(sets[k], 0) for k in PAIRS))
    assert decode(raw) == sets
    best = min(
        tuple(mask(sets[perm[i], perm[j]], t) for i, j in PAIRS)
        for perm in permutations(range(4))
        for t in range(e)
    )
    return (e, p, g, *best)


def neighbourhood(row, part):
    e, p, g = row[:3]
    assert 0 <= part < 4
    sets = decode(row)
    vertices = [(i, x) for i in range(4) if i != part for x in sorted(sets[part, i])]
    adj = [
        [int(i != j and (y - x) % p in sets.get((i, j), ())) for j, y in vertices]
        for i, x in vertices
    ]
    return vertices, adj


def orbit_matrix(row, part):
    """Code 0 for the diagonal, 1 for an edge, 2 onward for free orbits."""
    e, p, g = row[:3]
    V, adj = neighbourhood(row, part)
    ix = {v: i for i, v in enumerate(V)}
    perm = [ix[i, x * pow(g, e, p) % p] for i, x in V]
    M = [[0 if a == b else 1 if adj[a][b] else -1 for b in range(len(V))] for a in range(len(V))]
    free = []
    for i in range(len(V)):
        for j in range(i):
            if M[i][j] >= 0:
                continue
            u, v = i, j
            while M[u][v] < 0:
                M[u][v] = M[v][u] = len(free) + 2
                u, v = perm[u], perm[v]
            free.append((i, j))
    return M, free


def positive(matrix):
    """Prove scale^2 W = LL^T + R, with L integral and R strictly diagonally dominant."""
    n = len(matrix)
    scale = 10**11
    L = [[] for _ in range(n)]
    radii = [0] * n
    for j in range(n):
        partial = matrix[j][j] * scale**2 - sum(map(mul, L[j], L[j]))
        # Reserve 1/100 of a unit on the diagonal for the residual.
        pivot = isqrt(partial - scale**2 // 100)
        assert pivot > 0
        L[j].append(pivot)
        for i in range(j + 1, n):
            x = matrix[i][j] * scale**2 - sum(map(mul, L[i], L[j]))
            a = x // pivot
            L[i].append(a)
            residual = abs(x - a * pivot)
            radii[i] += residual
            radii[j] += residual
        assert partial - pivot * pivot > radii[j]


def local_check(row, values):
    part, diag, weight, *rest = values
    assert diag > 0 and diag + 2 * weight < 0
    M, free = orbit_matrix(row, part)
    assert len(free) == len(rest)
    entries = [diag, weight, *rest]
    positive([[entries[x] for x in r] for r in M])


def verify(path):
    rows = [tuple(map(int, line.split())) for line in path.read_text().splitlines()]
    assert len(rows) == len(set(rows))
    count = Counter(row[0] for row in rows)
    assert count == {3: 15, 4: 151, 5: 692}
    left = set(rows)
    with (ROOT / "multiplier_local.txt").open() as f:
        for line in f:
            values = list(map(int, line.split()))
            row = tuple(values[:9])
            left.remove(row)
            local_check(row, values[9:])
    print(f"{len(rows)-len(left)} exact neighbourhood certificates", flush=True)
    names = {
        f.stem[len("cayley4_candidate_") :]
        for f in ROOT.glob("cayley4_candidate_*.json")
        if f.stem[len("cayley4_candidate_") :].startswith(("p", "e5_"))
    }
    names.update(census(5, "u"))
    triples = read_tests(ROOT / "multiplier_triples.txt")
    cycles = read_tests(ROOT / "multiplier_cycles.txt")
    assert set(triples).isdisjoint(cycles)
    assert names == set(triples) | set(cycles) | {"e5_p761"}
    for name in sorted(names):
        data = graph(name)
        left.remove(signature(data))
        candidate = ROOT / f"cayley4_candidate_{name}.json"
        if name in triples:
            check_triples(candidate, triples[name])
        elif name in cycles:
            check_cycles(name, cycles[name][0], cycles[name][1:])
        else:
            p, e = check_graph(candidate)
            check_aggregate(p, e, load(ROOT / "multiplier_aggregate.txt")[p, e])
    assert not left
    print(f"All {len(rows)} patterns accounted for. Counts by index: {dict(count)}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    verify(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "multiplier_census.txt")
