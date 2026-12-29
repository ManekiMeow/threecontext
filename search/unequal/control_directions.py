"""A signed test of all averaged equations. No PSD or feasibility claim."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product

from five_directions import averaged, marked_row


def formal_support(n):
    # The first nine noncentral rows realize every pair of singleton
    # or empty masks. At size eleven the last row has mask (3,1).
    C, A, B = list(range(n)), list(range(n, n + 10)), list(range(n + 10, 31))
    groups = [[K[:1], K[1:2], K[2:-5], K[-5:-2], K[-2:]] for K in (A, B)]
    labels = [None] + list(product(range(3), repeat=2))
    if n == 11:
        labels.append((3, 1))
    adj = [set() for _ in range(31)]

    def edge(i, j):
        adj[i].add(j)
        adj[j].add(i)

    for i, g in enumerate(groups):
        for j in (0, 1):
            edge(0, g[j][0])
        for h in (1, 2, 3):
            for j in g[h + 1]:
                for bit in (1, 2):
                    if h & bit:
                        edge(j, groups[1 - i][bit - 1][0])
        for y in C[1:]:
            a, b = labels[y][i], labels[y][1 - i]
            for bit in (1, 2):
                if a & bit:
                    edge(y, g[bit - 1][0])
            for h in (1, 2, 3):
                if not h & b:
                    for j in g[h + 1]:
                        if j not in (A[-1], B[-1]) or a == 1:
                            edge(y, j)
    # This one edge joins the two components on A,B.
    edge(A[-1], B[-1])
    assert all(not adj[i] & adj[j] for i in range(31) for j in adj[i])

    # Signed cross-products on the graph satisfying the state equations.
    W = [[Q(0) for _ in range(31)] for _ in range(31)]
    for J in (A, B, C):
        weights = [100 + 7 * i % 11 for i in J]
        for i, weight in zip(J, weights, strict=True):
            W[i][i] = Q(weight, sum(weights))
    for J, K in combinations((A, B, C), 2):
        stack, parent = [J[0]], {J[0]: None}
        for i in stack:
            for j in sorted(adj[i].intersection(J + K)):
                if j not in parent:
                    parent[j] = i
                    stack.append(j)
        assert set(parent) == set(J + K)
        rem = {i: W[i][i] for i in stack}
        for i, j in product(J, K):
            if j in adj[i] and parent[i] != j and parent[j] != i:
                W[i][j] = W[j][i] = Q((i * j + 331) % 23 - 10, 1001)
                rem[i] -= W[i][j]
                rem[j] -= W[i][j]
        for i in reversed(stack[1:]):
            j = parent[i]
            W[i][j] = W[j][i] = rem[i]
            rem[j] -= rem[i]
    assert all(sum(W[i][j] for j in J) == W[i][i] for i in range(31) for J in (A, B, C))
    return groups, labels, adj, W


def check(n):
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    groups, labels, adj, W = formal_support(n)
    sys = averaged(n)
    moments = defaultdict(int)
    moments[0] = 1

    @lru_cache(None)
    def proj(J, H):
        return {i: sum(W[i][j] for j in J) / W[i][i] for i in H}

    @lru_cache(None)
    def gram(J, H, K, L):
        return sum(x * y * W[i][j] for i, x in proj(J, H).items() for j, y in proj(K, L).items())

    def value(key, G):
        name, *args = key
        if name == "moment":
            return Q(1)
        if name == "p":
            return sum(W[i][i] for i in G[args[0]])
        if name == "u":
            J, H = [G[t] for t in args]
            return sum(W[i][j] for i in J for j in H)
        if name == "tr":
            J, H = [G[t] for t in args]
            return sum(W[i][i] for i in J) * sum(
                W[i][j] ** 2 / (W[i][i] * W[j][j]) for i in J for j in H
            )
        assert name == "g"
        return gram(*(G[t] for t in args))

    patterns = [(0, 0), (1, 0), (1, 1)]
    if n == 11:
        patterns.append((3, 1))
    for a in patterns:
        o, _ = marked_row(a, n)
        for y in range(1, n):
            if sum(t.bit_count() for t in labels[y]) != sum(t.bit_count() for t in a):
                continue
            aligned = []
            for h, f, g in product(range(2), repeat=3):
                P = [[0], [y], [z for z in range(1, n) if z != y]]
                for i, flag in enumerate((f, g)):
                    A = groups[i ^ h]
                    P += [A[flag], A[1 - flag], A[2 + (g, f)[i]], A[3 - (g, f)[i]], A[4]]
                if all(
                    (y in adj[P[3 + 5 * i + j][0]]) == bool(a[i] & (j + 1))
                    for i in (0, 1)
                    for j in (0, 1)
                ):
                    aligned.append([tuple(J) for J in P])
            assert len(aligned) == len(o.autos)
            for G in aligned:
                for i, j in combinations(range(len(G)), 2):
                    if o.adj(i, j) is not None:
                        assert all((u in adj[v]) == o.adj(i, j) for u, v in product(G[i], G[j]))
                for key, j in o.ids.items():
                    if (a, j) in sys.ids:
                        moments[sys.ids[a, j]] += value(key, G) / ((n - 1) * len(aligned))
    assert len(moments) == len(sys.ids)
    assert all(not sum(v * moments[i] for i, v in row.items()) for row in sys.eq)
    print(len(moments), "moment values and", len(sys.eq), "equations checked")


if __name__ == "__main__":
    check(10)
    check(11)
