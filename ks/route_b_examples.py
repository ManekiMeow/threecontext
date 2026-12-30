"""Exact checks for the two Route B graphs in RESULTS.md, section 5.4.

Run python ks/route_b_examples.py. No solver or external packages are needed.
H records allowed nonorthogonal pairs. The d=16 calculation works with
groups of two independent clones, with all four edges between adjacent groups.
"""

from collections import Counter
from itertools import combinations, product


def shrikhande(x, y):
    return tuple((int(i) - int(j)) % 4 for i, j in zip(x, y)) in {
        (1, 0), (3, 0), (0, 1), (0, 3), (1, 1), (3, 3)
    }


def graph8():
    # Vertex kxy has layer k and Shrikhande coordinates x,y.
    # Bit 4u+v of row 4x+y joins 0xy to 1uv.
    cross = (
        0xDA7A, 0xA4B4, 0x70DA, 0x14A4, 0x8582, 0x5E0B, 0x8785, 0x5B5E,
        0x3A9A, 0xA5E5, 0x903A, 0x45A5, 0xA5A8, 0x5306, 0xADA5, 0x5653,
    )
    parts = [[f"{k}{x}{y}" for k, x, y in product(range(2), range(a, 4, 2), range(b, 4, 2))]
             for a, b in product(range(2), repeat=2)]
    adj = {v: set() for part in parts for v in part}
    for v, w in combinations(sorted(adj), 2):
        if v[0] == w[0]:
            edge = shrikhande(v[1:], w[1:])
        else:
            edge = cross[int(v[1:], 4)] & (1 << int(w[1:], 4))
        if edge:
            adj[v].add(w)
            adj[w].add(v)
    return adj, list(map(set, parts))


def graph16():
    # Group xyk has coordinates x,y and layer k. Within each parity part
    # order by k, then x, then y. Bit j in byte i gives the i,j entry
    # of the entire bipartite block, including the within-layer edges.
    masks = {
        (0, 1): "43 53 1c 0f f0 b5 c7 c4",
        (0, 2): "15 8e 35 8e f6 a3 d8 a0",
        (0, 3): "89 af cf 99 9a fc f9 98",
        (1, 2): "b6 99 b9 86 e1 94 97 fa",
        (1, 3): "9f da af 8a f9 a8 fa ae",
        (2, 3): "9f 8f bc 8c fc fa c8 cf",
    }
    parts = [[f"{x}{y}{k}" for k, x, y in product(range(2), range(a, 4, 2), range(b, 4, 2))]
             for a, b in product(range(2), repeat=2)]
    adj = {v: set() for part in parts for v in part}
    for (a, b), rows in masks.items():
        for v, mask in zip(parts[a], bytes.fromhex(rows)):
            for j, w in enumerate(parts[b]):
                if mask & (1 << j):
                    adj[v].add(w)
                    adj[w].add(v)
    return adj, list(map(set, parts))


def check_graph(adj, parts, copies):
    # The two spanning Shrikhande layers give the theta bound. Each layer
    # has degree 6 and adjacency S satisfying S^2 = 4I + 2J.
    groups = set(adj)
    assert len(groups) == 32 and all(len(p) == 8 for p in parts)
    fours = []
    for k in "01":
        coords = (f"{x}{y}" for x, y in product(range(4), repeat=2))
        layer = {(k + xy if copies == 1 else xy + k): xy for xy in coords}
        sub = {v: {w for w in layer if shrikhande(layer[v], layer[w])} for v in layer}
        for v in layer:
            assert len(sub[v]) == 6 and sub[v] <= adj[v]
        assert all(len(sub[v] & sub[w]) == 2 for v, w in combinations(layer, 2))
        fours.append([set(c) for c in combinations(layer, 4)
                      if all(w not in adj[v] for v, w in combinations(c, 2))])

    # The layer bound forces an independent set of size 8*copies to
    # include every clone of exactly four groups from each layer.
    bases = [a | b for a, b in product(*fours) if all(w not in adj[v] for v, w in product(a, b))]
    assert all(p in bases for p in parts)
    k4s = [set(t) for t in product(*parts) if all(w in adj[v] for v, w in combinations(t, 2))]
    assert set.union(*k4s) == groups
    mixed = [b for b in bases if sum(bool(p & b) for p in parts) >= 3]
    assert all(t & b for t in k4s for b in bases if b not in mixed)
    misses = Counter(sum(t.isdisjoint(b) for b in mixed) for t in k4s)
    shapes = Counter(tuple(sorted(copies * len(p & b) for p in parts)) for b in mixed)
    if copies == 1:
        assert len(bases) == 12 and len(k4s) == 88
        assert shapes == {(0, 2, 2, 4): 4} and misses == {1: 80, 3: 8}
        assert all(sum(t.isdisjoint(b) for t in k4s) == 26 for b in mixed)
        choice = {"000", "001", "110", "111"}
        blocker = set("002 010 022 030 100 102 121 123".split())
        assert choice in k4s and blocker in mixed and choice.isdisjoint(blocker)
    else:
        assert len(bases) == 10 and len(k4s) == 215
        assert shapes == {(0, 4, 4, 8): 5, (4, 4, 4, 4): 1}
        assert misses == {1: 115, 3: 100}

    # Support tests in the four covers at d=8, and in every basis at d=16.
    # A pair of clones from the same group has an even number of common neighbours.
    for b in parts if copies == 1 else bases:
        assert all(copies * len(adj[v] & b) >= 3 for v in groups - b)
        for v, w in combinations(groups - b, 2):
            n = copies * len(adj[v] & adj[w] & b)
            assert (n > 0 if w in adj[v] else n != 1)
    for b, c in combinations(bases, 2):
        assert copies * len(b - c) >= 2
        for v in groups:
            support = adj[v] | {v}
            assert bool(support & (b - c)) == bool(support & (c - b))
    # Connected support excludes a common coordinate split.
    seen = {min(groups)}
    while True:
        new = set.union(*(adj[v] for v in seen)) - seen
        if not new:
            break
        seen.update(new)
    assert seen == groups
    edges = sum(map(len, adj.values())) // 2
    assert edges == (216 if copies == 1 else 215)
    print(f"d={8*copies}: {edges*copies**2} edges in H, {len(bases)} bases, "
          f"{len(k4s)*copies**4} blocked K4s")
    return bases


def check_colouring(adj, copies, weights, fractional, integral):
    # A clique of H uses at most one vertex of each part. Each clone
    # gets the same dual weight, and each primal class lifts once per
    # clone index. All weights use integer numerators.
    def clique(t):
        return all(w in adj[v] for v, w in combinations(t, 2))

    denominator, zero, double = weights
    dual = {v: 1 for v in adj}
    dual.update(dict.fromkeys(zero.split(), 0))
    dual.update(dict.fromkeys(double.split(), 2))
    for k in range(1, 5):
        for t in combinations(adj, k):
            if clique(t):
                assert sum(dual[v] for v in t) <= denominator
    classes = [s.split() for s in integral.splitlines()]
    assert sorted(v for t in classes for v in t) == sorted(adj)
    assert all(clique(t) for t in classes)
    if fractional:
        cover = Counter()
        for row in fractional.splitlines():
            weight, *t = row.split()
            assert clique(t) and int(weight) > 0
            cover.update(dict.fromkeys(t, int(weight)))
        assert min(cover[v] for v in adj) >= 9
        assert sum(int(row.split()[0]) for row in fractional.splitlines()) == 84
        assert sum(dual.values()) == 28 and denominator == 3 and len(classes) == 10
    else:
        assert sum(dual.values()) == 36 and denominator == 4 and len(classes) * copies == 18


# Fractional colour classes with weights in ninths, and an integral colouring.
FRACTIONAL = """
4 000 001 110 111
3 000 003 010
1 000 011 103 132
1 000 033 121 132
4 001 002 131
1 001 012 102 113
5 002 103 110 113
1 003 032 033 122
5 003 032 111 122
6 010 020 021 113
8 011 100 101 130
8 012 022 133
3 013 023 102 132
6 013 112 123
3 020 030 103 113
1 021 031 032 120
1 021 032 100 133
1 021 032 102 131
1 022 033 101 130
6 023 030 033 122
8 031 120 121
4 102 131 132
3 112 113 123
""".strip()
INTEGRAL = """
000 001 110 111
010 011 101
002 003 013 130
012 022 133
020 030 103 113
021 032 100
023 033 122
031 120 121
102 131 132
112 123
""".strip()
INTEGRAL16 = """
021 031 131
111 121 221
220 230 300
231 310 320
000 030 101 330
001 011 301 331
010 020 110 120
100 130 200 210
201 211 311 321
""".strip()


def support_round(adj, bases):
    """Delete an allowed pair if some basis expansion has no possible term."""
    gone = [(x, y) for x in adj for y in adj[x] if x < y and
            any(x not in b and y not in b and not adj[x] & adj[y] & b for b in bases)]
    for x, y in gone:
        adj[x].remove(y)
        adj[y].remove(x)
    return len(gone)


def verify8():
    adj, parts = graph8()
    bases = check_graph(adj, parts, 1)
    weights = (3, "000 013 032 113 122 130", "003 123")
    check_colouring(adj, 1, weights, FRACTIONAL, INTEGRAL)
    target = set("001 003 020 022 100 112 120 132".split())
    b = set("002 011 020 033 102 111 120 133".split())
    c = set("003 011 023 031 110 112 131 133".split())
    assert all(s in bases for s in (target, b, c))
    assert adj["010"] & target == {"003", "020", "120"}
    for x, basis in [("003", b), ("020", c), ("120", c)]:
        assert x not in basis and "010" not in basis and not adj["010"] & adj[x] & basis
    removed = support_round(adj, bases)
    assert removed == 26 and not adj["010"] & target
    print("  chi_f(G) = 28/3, chi(G) = 10. Vertex 010 is orthogonal to an entire basis.")


def verify16():
    adj, parts = graph16()
    bases = check_graph(adj, parts, 2)
    weights = (4, "330 331", "000 031 221 230 301 320")
    check_colouring(adj, 2, weights, None, INTEGRAL16)

    # In either clone of 100 the two pairs of bases each carry mass 2.
    # The excess terms on the left therefore vanish for both clones.
    c = set("000 111 120 131 200 301 320 321".split())
    d = set("021 101 110 130 221 300 301 320".split())
    assert c in bases and d in bases and "100" not in c | d
    n = adj["100"]
    left = Counter(n & parts[0]) + Counter(n & parts[3])
    right = Counter(n & c) + Counter(n & d)
    assert left == right + Counter(["310", "330", "331"])

    # Use just one forced zero. Every deletion holds for all clone pairs.
    adj["100"].remove("310")
    adj["310"].remove("100")
    counts = []
    while True:
        count = support_round(adj, bases)
        if count == 0:
            break
        counts.append(count)
    assert counts == [2, 7, 13, 21, 37, 44, 48, 36, 6]
    assert not any(adj.values())
    print("  chi_f(G) = chi(G) = 18. All group edges are eliminated.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    verify8()
    verify16()
