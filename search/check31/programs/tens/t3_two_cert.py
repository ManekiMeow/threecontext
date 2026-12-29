"""The two four-regular graphs that survive the reflection bound: exact dual with the zero rectangles of the third context.

x runs over the 20 events of A and B, m_x their masses, Gamma = real Gram matrix of the weighted vectors (diagonal m, zero inside a
context and off the edges, edge entries with row and column sums m), Omega = real part of the Gram matrix of their projections to the
third context.  Gamma - Omega >= 0; Omega = sum over the events v of C of (real parts of) rank one matrices supported on independent
sets of the bipartite graph; sum_{y in A} Omega_xy = sum_{y in B} Omega_xy = m_x.
Dual: symmetric Lam >= 0, vectors al, be, la with 2 Lam_ij = la_i + la_j on edges and
   Lam - sym(al 1_A^T) - sym(be 1_B^T) >= 0 on every maximal independent set.   Then
   0 <= sum_x m_x ( Lam_xx + la_x - al_x - be_x ).   Contradiction if every bracket is negative."""
import itertools, json, sys, time
import numpy as np, scipy.sparse as sp
from fractions import Fraction as F

GR = {'A': "27 116 204 294 408 449 533 553 674 834", 'B': "15 51 106 153 340 420 568 708 833 898"}
def graph(s): return np.array([[r >> j & 1 for j in range(10)] for r in map(int, s.split())])
def maximal(H):
    out = set(); full = frozenset(range(10))
    for t in range(1 << 10):
        T = [i for i in range(10) if t >> i & 1]
        U = [j for j in range(10) if not any(H[i, j] for i in T)]
        T2 = [i for i in range(10) if not any(H[i, j] for j in U)]
        out.add((tuple(T2), tuple(U)))
    # every pair (T,U) that is closed on both sides; drop those contained in another one
    out = [(set(a), set(b)) for a, b in out]
    return sorted([sorted(a) + [10 + j for j in sorted(b)] for a, b in out if not any((a <= c and b <= d and (a, b) != (c, d)) for c, d in out)])
def leading_ok(M):
    """positive definite, integers, fraction free elimination without pivoting"""
    a = [r[:] for r in M]; last = 1; n = len(a)
    for k in range(n):
        if a[k][k] <= 0: return False
        for i in range(k + 1, n):
            for j in range(k + 1, n): a[i][j] = (a[i][j] * a[k][k] - a[i][k] * a[k][j]) // last
        last = a[k][k]
    return True
def solve(H, sets):
    import clarabel
    E = [(i, 10 + j) for i in range(10) for j in range(10) if H[i, j]]; nonE = [(x, y) for x in range(20) for y in range(x, 20) if (x, y) not in set(E)]
    pos = {e: k for k, e in enumerate(nonE)}; nl = len(nonE); al = nl; be = nl + 20; la = nl + 40; T = nl + 60; nv = T + 1
    def lam(x, y):
        if x > y: x, y = y, x
        return {pos[x, y]: 1.} if (x, y) in pos else {la + x: .5, la + y: .5}
    rows, cols, vals, h, cones = [], [], [], [], []; r = 0
    # brackets <= -t ; box; maximize t
    for x in range(20):
        for k, v in {**lam(x, x), la + x: 1., al + x: -1., be + x: -1., T: 1.}.items(): rows.append(r); cols.append(k); vals.append(v)
        h.append(0.); r += 1
    for k in range(nv - 1):
        for s in (1., -1.): rows.append(r); cols.append(k); vals.append(s); h.append(4.); r += 1
    cones.append(clarabel.NonnegativeConeT(r)); eps = 2e-3; s2 = np.sqrt(2)
    for S, full in [(list(range(20)), True)] + [(s, False) for s in sets]:
        for c in range(len(S)):
            for i in range(c + 1):
                x, y = S[i], S[c]; d = dict(lam(x, y))
                if not full:
                    # sym(al 1_A^T)_{xy} = (al_x [y in A] + al_y [x in A])/2
                    for u, w in ((x, y), (y, x)):
                        k = (al if w < 10 else be) + u; d[k] = d.get(k, 0.) - .5
                sc = 1. if i == c else s2
                for k, v in d.items(): rows.append(r); cols.append(k); vals.append(-v * sc)
                h.append(-eps if i == c else 0.); r += 1
        cones.append(clarabel.PSDTriangleConeT(len(S)))
    G = sp.csc_matrix((vals, (rows, cols)), shape=(r, nv)); q = np.zeros(nv); q[T] = -1
    st = clarabel.DefaultSettings(); st.verbose = False; st.max_threads = 1; st.time_limit = 80
    sol = clarabel.DefaultSolver(sp.csc_matrix((nv, nv)), q, G, np.array(h), cones, st).solve()
    z = np.array(sol.x); return str(sol.status), z[T], z, pos, (al, be, la)
def check(H, sets, z, pos, off, D=10 ** 4):
    al, be, la = off; Z = [int(round(v * D)) for v in z[:-1]]
    LA = Z[la:la + 20]; AL = Z[al:al + 20]; BE = Z[be:be + 20]
    L2 = [[0] * 20 for _ in range(20)]                                     # 2 D Lam
    for x in range(20):
        for y in range(x, 20): L2[x][y] = L2[y][x] = 2 * Z[pos[x, y]] if (x, y) in pos else LA[x] + LA[y]
    assert leading_ok(L2)
    M = [[L2[x][y] - (AL[x] if y < 10 else BE[x]) - (AL[y] if x < 10 else BE[y]) for y in range(20)] for x in range(20)]
    for S in sets: assert leading_ok([[M[x][y] for y in S] for x in S]), S
    br = [F(L2[x][x], 2) + LA[x] - AL[x] - BE[x] for x in range(20)]
    return float(max(br)) / D, {'L2': L2, 'al': AL, 'be': BE, 'la': LA}
if __name__ == '__main__':
    out = {}
    for name in GR:
        t = time.time(); H = graph(GR[name]); sets = maximal(H)
        # every independent set lies in a listed one
        for i in range(1 << 10):
            T = [k for k in range(10) if i >> k & 1]; U = [j for j in range(10) if not any(H[k, j] for k in T)]
            assert any(set(T) | {10 + j for j in U} <= set(S) for S in sets)
        st, val, z, pos, off = solve(H, sets); print(name, 'maximal independent sets', len(sets), 'solver', st, 't =', val, 'time', round(time.time() - t, 1), flush=True)
        b, c = check(H, sets, z, pos, off); print('   exact: largest bracket', b); assert b < 0; out[name] = {'rows': GR[name], **c}
    json.dump(out, open('t3_two_cert.json', 'w'))
