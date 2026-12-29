"""Independent exact check of the dual certificates for the eight regular pairs (t3_two_cert.json, t3_six_cert.json).
Data: symmetric Lam (20x20), al, be, la, all rational.  Checked for the graph H of the certificate:
 (1) Lam positive definite;  (2) 2 Lam_xy = la_x + la_y on every edge xy;
 (3) for EVERY independent set S of the bipartite graph the matrix Lam_xy - (g_x(y) + g_y(x))/2 on S is positive definite, where
     g_x(y) = al_x for y in A and be_x for y in B  (enough: the inclusion-maximal S, all other matrices are principal submatrices);
 (4) Lam_xx + la_x - al_x - be_x < 0 for all 20 events."""
import json
from fractions import Fraction as F
LIST = {(27, 116, 204, 294, 408, 449, 533, 553, 674, 834), (15, 51, 106, 153, 340, 420, 568, 708, 833, 898), (29, 43, 198, 294, 368, 401, 581, 658, 680, 840), (147, 204, 226, 282, 308, 325, 519, 553, 600, 928), (15, 170, 212, 281, 338, 420, 562, 588, 609, 897), (15, 83, 180, 293, 408, 450, 562, 616, 649, 836), (19, 73, 98, 164, 208, 262, 296, 532, 648, 769), (41, 50, 84, 131, 152, 262, 352, 584, 644, 769)}
def pd(M):
    """LDL^T over the rationals"""
    a = [[F(x) for x in r] for r in M]; n = len(a)
    for k in range(n):
        if a[k][k] <= 0: return False
        for i in range(k + 1, n):
            if a[i][k]:
                f = a[i][k] / a[k][k]
                for j in range(k, n): a[i][j] -= f * a[k][j]
    return True
def limit(x, d=720): return F(round(x * d), d)
seen = set()
for file in ('t3_two_cert.json', 't3_six_cert.json'):
    for name, c in json.load(open(file)).items():
        rows = tuple(map(int, c['rows'].split())); seen.add(rows); nb = [[y for y in range(20) if (x < 10 <= y and rows[x] >> (y - 10) & 1) or (y < 10 <= x and rows[y] >> (x - 10) & 1)] for x in range(20)]
        D = 10 ** 4; Lam = [[F(v, 2 * D) for v in r] for r in c['L2']]; al, be, la = ([F(v, D) for v in c[k]] for k in ('al', 'be', 'la'))
        assert all(Lam[x][y] == Lam[y][x] for x in range(20) for y in range(20)) and pd(Lam)
        assert all(2 * Lam[x][y] == la[x] + la[y] for x in range(20) for y in nb[x])
        # maximal independent sets by the closure T -> U = non-neighbours of T -> T' = non-neighbours of U
        ind = set()
        for t in range(1 << 10):
            T = [x for x in range(10) if t >> x & 1]; U = [y for y in range(10, 20) if not any(x in T for x in nb[y])]; T2 = [x for x in range(10) if not any(y in U for y in nb[x])]
            assert set(T) <= set(T2); ind.add(frozenset(T2 + U))
        top = [S for S in ind if not any(S < R for R in ind)]
        for S in top:
            S = sorted(S); assert not any(y in nb[x] for x in S for y in S)
            g = lambda x, y: al[x] if y < 10 else be[x]
            assert pd([[Lam[x][y] - (g(x, y) + g(y, x)) / 2 for y in S] for x in S])
        br = [Lam[x][x] + la[x] - al[x] - be[x] for x in range(20)]; assert max(br) < 0
        deg = {len(v) for v in nb}; print(name, 'degree', deg, 'maximal independent sets', len(top), 'largest bracket', max(br), float(max(br)), flush=True)
assert seen == LIST; print('all eight graphs excluded')
