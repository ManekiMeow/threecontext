"""T1. Exact proof of H = 3 sum_{i in I} sqrt(p_i) < 887/100 for nine rows I facing a ten.  Own program, integers/fractions only
in every decision (floating point is used only to propose dual matrices).

V = 9x10 sign matrix with an even number of -1 in every column (column switches do not change M = V Q V^T), B = V^T V with
off-diagonal entries 9,5,1,-3,-7 of weight k = (b^2-1)/8 = 10,3,0,1,6.  K = total weight, d_i = weighted degrees, c = K - max d_i.
"""
import itertools, math, sys, time
from fractions import Fraction as Fr
from math import isqrt
import numpy as np
import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher

TARGET = Fr(887, 100)
VAL = {1: -3, 3: 5, 6: -7}

# ---------------------------------------------------------------- exact linear algebra
def adjugate(M):
    """fraction-free Gauss-Jordan for a positive definite integer matrix; returns det, adj; None if some leading minor <= 0"""
    n = len(M); a = [list(map(int, M[i])) + [int(i == j) for j in range(n)] for i in range(n)]; last = 1
    for k in range(n):
        p = a[k][k]
        if p <= 0: return None
        for i in range(n):
            if i != k:
                f = a[i][k]
                row = [p * x - f * y for x, y in zip(a[i], a[k])]
                assert all(x % last == 0 for x in row)
                a[i] = [x // last for x in row]
        last = p
    adj = [r[n:] for r in a]
    for i in range(n):
        for j in range(n):
            assert sum(int(M[i][k]) * adj[k][j] for k in range(n)) == (last if i == j else 0)
    return last, adj

def quad(A, x, y=None):
    y = x if y is None else y
    return sum(xi * sum(a * yj for a, yj in zip(r, y)) for xi, r in zip(x, A))

# ---------------------------------------------------------------- analytic part (deletion weight at least seven)
def analytic():
    D0 = Fr(299, 40); a, b = Fr(37, 40), Fr(293, 200)
    assert 72 < TARGET ** 2                                   # rank at most eight
    # singular value t >= b:  t + sqrt(8(9-t^2)) decreases for t >= 1 and is < TARGET at b
    assert 1 < b < TARGET and (TARGET - b) ** 2 > 8 * (9 - b * b)
    # otherwise sqrt(u) <= a + (u-a^2)/(2a) - (u-a^2)^2/(2a(a+b)^2); sum (u-1)^2 = 16 D/81
    up = 9 * a + 9 * (1 - a * a) / (2 * a) - (Fr(16, 81) * D0 + 9 * (1 - a * a) ** 2) / (2 * a * (a + b) ** 2)
    assert up < TARGET
    for K in range(10, 16):
        d = K - 7; assert 0 < d <= 10 and Fr(10 + d, 2 * K) <= 1
        assert K - Fr(1, 2) - d + Fr((10 + d) * d, 4 * K) >= D0
    # K >= 16, u = 9: a term is positive iff d_i >= K-8; n(K-8) <= 2K gives n <= 4 (2K/(K-8) decreases, equals 4 at 16); u-K+d_i <= 2
    assert Fr(32, 8) == 4 and 9 - Fr(1, 2) - Fr(4 * 4, 20) >= D0
    # K <= 9: d_i <= K-7 <= 2 on ten vertices: 2K <= 10(K-7) forces K >= 9 (or K = 0, then c = 0)
    assert all(2 * K > 10 * max(0, K - 7) for K in range(1, 9))
    return up

# ---------------------------------------------------------------- weighted graphs on nine vertices
def wgraphs(cost):
    level = {0: [nx.empty_graph(9)]}
    em = lambda x, y: x['w'] == y['w']
    for c in range(1, cost + 1):
        out, buckets = [], {}
        for w in (1, 3, 6):
            for g in level.get(c - w, []):
                for i, j in itertools.combinations(range(9), 2):
                    if g.has_edge(i, j): continue
                    h = g.copy(); h.add_edge(i, j, w=w)
                    inv = tuple(sorted(tuple(sorted((d['w'], h.degree(u)) for _, u, d in h.edges(v, data=True))) for v in h))
                    if any(nx.is_isomorphic(x, h, edge_match=em) for x in buckets.setdefault(inv, [])): continue
                    buckets[inv].append(h); out.append(h)
        level[c] = out
    return level[cost]

def coefficient(c):
    """number of labelled weight assignments on the 36 pairs with total weight c"""
    p = [1] + [0] * c
    for _ in range(36):
        q = [0] * (c + 1)
        for w in (0, 1, 3, 6):
            for t in range(c + 1 - w): q[t + w] += p[t]
        p = q
    return p[c]

def automorphisms(g):
    """isolated vertices separately, the rest by the matcher"""
    core = g.subgraph([v for v in g if g.degree(v)])
    n = sum(1 for _ in GraphMatcher(core, core, edge_match=lambda x, y: x['w'] == y['w']).isomorphisms_iter())
    return n * math.factorial(9 - len(core))

def gram(g):
    G = [[9 if i == j else 1 for j in range(9)] for i in range(9)]
    for i, j, d in g.edges(data=True): G[i][j] = G[j][i] = VAL[d['w']]
    return G

HV = np.array(list(itertools.product((1, -3, 5, -7, 9), repeat=9)), dtype=np.int64)
HW = (HV * HV - 1) // 8; HS = HW.sum(1)

def extensions(g, c, need_K=True):
    """all h (sorted inside the classes of vertices that are exchangeable in G) with: the last column has maximal degree,
    B positive semidefinite of rank nine.  Yields (G', h') with G' an invertible nine-column Gram of the same ten columns."""
    G = gram(g); Gn = np.array(G)
    deg = ((Gn * Gn - 1) // 8).sum(1) - 10
    ok = (deg[None, :] + HW <= HS[:, None]).all(1)
    if need_K: ok &= c + HS >= 8
    for i, j in itertools.combinations(range(9), 2):
        if all(G[i][k] == G[j][k] for k in range(9) if k not in (i, j)): ok &= HV[:, i] <= HV[:, j]
    idx = np.nonzero(ok)[0]
    r = adjugate(G)
    if r is not None:
        det, adj = r
        if isqrt(det) ** 2 != det: return 'nonsquare', []
        A = np.array(adj, dtype=np.int64)
        assert 81 * 81 * np.abs(A).max() < 2 ** 62
        h = HV[idx]; q = ((h @ A) * h).sum(1)
        return 'square', [(G, list(map(int, HV[i]))) for i in idx[q == 9 * det]]
    # no positive definite: find out whether indefinite or singular semidefinite
    w, U = np.linalg.eigh(Gn.astype(float))
    if w[0] < -1e-6:
        z = np.rint(U[:, 0] / np.abs(U[:, 0]).max() * 12).astype(int)
        assert int(z @ Gn @ z) < 0
        return 'indefinite', []
    # singular: null vector and an invertible principal submatrix of order eight
    z = np.rint(U[:, 0] / np.abs(U[:, 0]).max()).astype(int)
    assert not (Gn @ z).any()
    s = int(np.nonzero(z)[0][0]); keep = [i for i in range(9) if i != s]
    d8, a8 = adjugate([[G[i][j] for j in keep] for i in keep])       # positive definite of order 8, so G has rank 8
    A = np.array(a8, dtype=np.int64)
    h = HV[idx]; hk = h[:, keep]; q = ((hk @ A) * hk).sum(1)
    good = (h @ z == 0) & (q < 9 * d8)                               # rank nine; q = 9 det would be rank eight
    out = []
    for i in idx[good]:
        h1 = list(map(int, HV[i]))
        B = [G[k] + [h1[k]] for k in range(9)] + [h1 + [9]]
        cols = keep + [9]
        G2 = [[B[x][y] for y in cols] for x in cols]; h2 = [B[s][y] for y in cols]
        det2 = adjugate(G2)[0]
        assert quad(adjugate(G2)[1], h2) == 9 * det2
        if isqrt(det2) ** 2 == det2: out.append((G2, h2))
    return 'singular', out

# ---------------------------------------------------------------- dual certificates
SC = 10 ** 6
def exact_value(G, h, R):
    """2H <= tr(G^-1 R) + sum_j q_j b_j^T R^-1 b_j,  b_j the columns of [G,h]; q in the capped simplex"""
    d, a = adjugate(G); r = adjugate(R)
    if r is None: return None
    e, f = r
    t = Fr(sum(a[i][j] * R[i][j] for i in range(9) for j in range(9)), d * SC)
    c = [quad(f, b) for b in G + [h]]
    return (t + Fr((sum(c) - min(c)) * SC, 9 * e)) / 2

def propose(G, h, q):
    Gf = np.array(G, float); Bc = np.array(G + [h], float)            # rows b_j
    Ch = np.linalg.cholesky(Gf)                                       # G = Ch Ch^T, take A = Ch^T, v_j = Ch^-1 b_j
    Vv = np.linalg.solve(Ch, Bc.T)
    w, U = np.linalg.eigh((Vv * q) @ Vv.T)
    P = (U * np.sqrt(np.maximum(w, 1e-12))) @ U.T
    R = Ch @ P @ Ch.T
    R = np.rint((R + R.T) / 2 * SC).astype(np.int64)
    return [[int(x) for x in r] for r in R]

def optimum(G, h):
    from scipy.optimize import minimize
    Gf = np.array(G, float); Ch = np.linalg.cholesky(Gf); V = np.linalg.solve(Ch, np.array(G + [h], float).T)
    def fg(q):
        w, U = np.linalg.eigh((V * q) @ V.T); s = np.sqrt(np.maximum(w, 1e-14)); Mi = (U / s) @ U.T
        return s.sum(), np.einsum('ij,ik,kj->j', V, Mi, V)
    r = minimize(lambda q: -fg(q)[0], np.full(10, .1), jac=lambda q: -.5 * fg(q)[1], bounds=[(1e-9, 1 / 9)] * 10, method='SLSQP',
                 constraints=[{'type': 'eq', 'fun': lambda q: q.sum() - 1, 'jac': lambda q: np.ones(10)}], options={'maxiter': 300, 'ftol': 1e-13})
    q = np.clip(r.x, 1e-9, 1 / 9); return q / q.sum(), fg(q / q.sum())[0]

def certify(G, h):
    v = exact_value(G, h, propose(G, h, np.full(10, .1)))
    if v is not None and v < TARGET: return v, 'uniform'
    q, f = optimum(G, h)
    v = exact_value(G, h, propose(G, h, q))
    return v, 'optimal' if v < TARGET else 'open'

if __name__ == '__main__':
    t0 = time.time()
    print('trace estimate with D >= 299/40:', float(analytic()))
    opened = []
    for c in range(7):
        gs = wgraphs(c)
        assert sum(math.factorial(9) // automorphisms(g) for g in gs) == coefficient(c)      # the list of classes is complete
        kinds = {}; n = 0; worst = Fr(0); how = {}
        for g in gs:
            kind, ext = extensions(g, c); kinds[kind] = kinds.get(kind, 0) + 1
            for G, h in ext:
                v, s = certify(G, h); n += 1; how[s] = how.get(s, 0) + 1
                if s == 'open': opened.append((c, G, h, float(v)))
                else: worst = max(worst, v)
        print('c', c, 'classes', len(gs), kinds, 'extensions', n, how, 'largest certified value', float(worst), 'time', round(time.time() - t0, 1), flush=True)
    # two cycles, c >= 7, K = 9
    for a in range(3, 5):
        for b in range(a, 10 - a):
            B = [[9 if i == j else 1 for j in range(10)] for i in range(10)]
            for i, j in [(i, (i + 1) % a) for i in range(a)] + [(a + i, a + (i + 1) % b) for i in range(b)] + [(i, i + 1) for i in range(a + b, 9)]: B[i][j] = B[j][i] = -3
            G = [r[1:] for r in B[1:]]; h = B[0][1:]; d, adj = adjugate(G); assert quad(adj, h) == 9 * d
            v, s = certify(G, h); print('cycles', a, b, 'det', d, 'square', isqrt(d) ** 2 == d, s, float(v)); assert v < TARGET
    print('open cases:', len(opened))
    import json
    json.dump([(c, G, h) for c, G, h, v in opened], open('t1_open.json', 'w'))
    for c, G, h, v in opened:
        print(c, 'edges', [(i, j, G[i][j]) for i in range(9) for j in range(i) if G[i][j] != 1], 'h', h, v)
