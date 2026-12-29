"""Exact signed forms on formal supports for the size changes in leaf_width.py.
This tests all model equations on six samples. It deliberately omits
inequalities and PSD signs as the formal Grams need not be PSD.
"""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product

import leaf_width as w


def build(m, n, h):
    C = list(range(10))
    A = list(range(10, 31 - m))
    B = list(range(31 - m, 31))
    H, J = A[:h], A[h:]
    b, D = B[0], B[1:]
    S, R = C[1 : n + 1], C[n + 1 :]
    adj = [set() for _ in range(31)]

    def edge(i, j):
        adj[i].add(j)
        adj[j].add(i)

    for i in [0] + S:
        edge(i, b)
    for i in H:
        edge(0, i)
    for i in C[1:]:
        edge(i, D[(i - 1) % len(D)])
        edge(i, D[i % len(D)])
        edge(i, H[(2 * i) % h])
        if i in S:
            edge(i, H[(2 * i + 1) % h])
        else:
            edge(i, J[(i - n - 1) % len(J)])
    for i, j in product(A, B):
        if not adj[i] & adj[j]:
            edge(i, j)
    assert adj[b] == set([0] + S + J)
    for i in range(31):
        for j in adj[i]:
            assert not adj[i] & adj[j]
    # Signed, nonuniform rational weights on the bipartite supports, with
    # every event constrained to have the prescribed row and column sums.
    W = [[Q(0) for i in range(31)] for j in range(31)]
    for L in (A, B, C):
        v = [100 + (i * 7 % 11) for i in L]
        for i, k in zip(L, v):
            W[i][i] = Q(k, sum(v))
    for L, K in combinations((A, B, C), 2):
        touched = {L[0]}
        parent = {}
        stack = [L[0]]
        for i in stack:
            for j in sorted(adj[i].intersection(L + K)):
                if j not in touched:
                    touched.add(j)
                    parent[j] = i
                    stack.append(j)
        assert set(L + K) == touched
        rem = {i: W[i][i] for i in L + K}
        for i, j in product(L, K):
            if j in adj[i] and parent.get(i) != j and parent.get(j) != i:
                W[i][j] = W[j][i] = Q((i * j + 331) % 23 - 10, 1001)
                rem[i] -= W[i][j]
                rem[j] -= W[i][j]
        for i in reversed(stack[1:]):
            j = parent[i]
            W[i][j] = W[j][i] = rem[i]
            rem[j] -= rem[i]
        assert rem[L[0]] == 0
    assert all(sum(W[i][j] for j in K) == W[i][i] for i in range(31) for K in (A, B, C))
    return A, B, C, S, R, H, J, D, b, adj, W


def evaluate(s):
    A, B, C, S, R, H, J, D, b, adj, W = build(s.m, s.n, s.h)

    # A vector in the formal span uses sparse coordinates relative to the f_i.
    def dot(v, w):
        return 9 * sum(r * p * W[i][j] for i, r in v.items() for j, p in w.items())

    def vec(ids):
        return {i: 1 for i in ids}

    def proj(v, L):
        return {i: sum(W[i][j] * p for j, p in v.items()) / W[i][i] for i in L}

    rv = [S, R, [0]]
    side = [H, J, D, [b]]
    out = defaultdict(int)
    out[0] = 1
    col = defaultdict(list)
    pair = defaultdict(list)
    for k, j in s.ids.items():
        if k[0] in ("m", "col"):
            col[k[1], k[2]].append((k, j))
        elif k[0] == "p":
            pair[k[1:4]].append((k, j))
        else:
            assert j == 0
    # Single-column projections
    for t, K in enumerate(side):
        for a in K:
            d = tuple(len(adj[a].intersection(L)) for L in [S, R])
            assert (t, d) in col
            opp = A if a in B else B
            U = [proj(vec(L), [a]) for L in rv] + [proj(vec([b]), [a])]
            V = [proj(proj(vec(L), opp), [a]) for L in rv]
            for k, idx in col[t, d]:
                tag = k[3]
                if tag == "count":
                    u = 1
                elif tag in ("energy", "e"):
                    u = 0
                    for y in rv[k[4]]:
                        v = vec([y])
                        if tag == "e":
                            v = proj(v, opp)
                        v = proj(v, [a])
                        u += dot(v, v)
                elif tag in ("hit", "miss"):
                    u = sum(9 * W[y][y] for y in rv[k[4]] if (y in adj[a]) == (tag == "hit"))
                elif tag == "w":
                    u = dot(V[k[4]], (U + V)[k[5]])
                else:
                    u = dot(U[k[3]], U[k[4]])
                out[idx] += u
    # Pair-cell moments
    for i, j in [(0, 0), (0, 1), (1, 1)]:
        for y, z in product(rv[i], rv[j]):
            if y == z:
                continue
            flags = tuple(int(bool(adj[y] & adj[z] & set(K))) for K in (H, J, D))
            (row,) = [r for r in s.rows[i, j] if r["flags"] == flags]
            regs = {}
            cells = {}
            counts = defaultdict(int)
            for tm, cols in row["cells"].items():
                t, m = tm
                E = [q for q in side[t] if (q in adj[y]) + 2 * (q in adj[z]) == m]
                counts[tm] = len(E)
                for role, colidx in cols.items():
                    v = vec(E) if role == 0 else proj(vec([[None, 0, y, z, b][role]]), E)
                    regs[colidx] = cells[t, m, role] = v
            for k, idx in pair[i, j, flags]:
                tag = k[4]
                if tag == "r":
                    u = 1
                elif tag in ("tx", "ty", "tz"):
                    f = {"tx": 0, "ty": y, "tz": z}[tag]
                    u = 9 * W[f][f]
                elif tag == "n":
                    u = counts[k[5:7]]
                elif tag == "g":
                    u = dot(cells[k[5:8]], cells[k[5:7] + (k[8],)])
                else:
                    assert tag == "w"
                    u = dot(regs[k[5]], regs[k[6]])
                out[idx] += u

    def read(q):
        return sum(v * out[i] for i, v in q.items())

    # Every equation should hold. Inspect entries of the aggregate fixed block too.
    errors = [(k, read(q)) for k, q in enumerate(s.eq) if read(q)]
    assert not errors, errors[:5]
    refs = [
        vec(C),
        vec([0]),
        vec([b]),
        vec(H),
        proj(vec([0]), H),
        proj(vec([b]), J),
        proj(vec([0]), [b]),
    ]
    for L in [S, R]:
        refs += [vec(L)]
        for T, items in [(H, [-1, None, 0]), (J, [-1, None, b]), (D, [-1, None]), ([b], [None])]:
            for key in items:
                total = defaultdict(int)
                for y in L:
                    E = set(T) & adj[y]
                    part = vec(E) if key == -1 else proj(vec([y if key is None else key]), E)
                    for i, k in part.items():
                        total[i] += k
                refs.append(total)
    assert len(refs) == len(s.G)
    for i, v in enumerate(refs):
        for j, u in enumerate(refs):
            assert read(s.G[i][j]) == s.sc * dot(v, u), (i, j)
    return len(s.eq), len(refs) ** 2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for t in w.TESTS:
        print(t, evaluate(w.Width(*t)))
