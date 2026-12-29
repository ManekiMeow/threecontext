"""S4. Exact checks: ordered path estimate 8/45, rank cut 10/9, fourth moment 7, and rational test of the operator identities."""
from fractions import Fraction as F
import random, itertools
OK = []
def T(n, c): OK.append(bool(c)); print("ok  " if c else "FAIL", n)
P = [[728, 387, 621], [387, 206, 330], [621, 330, 530]]; Q0 = [[8, 63, 39], [63, 530, 330], [39, 330, 206]]
det = lambda M: M[0][0] if len(M) == 1 else sum((-1)**j*M[0][j]*det([r[:j]+r[j+1:] for r in M[1:]]) for j in range(len(M)))
for n, M in (("P", P), ("Q0", Q0)): m = [det([r[:k] for r in M[:k]]) for k in (1, 2, 3)]; T(f"{n} positive definite, minors {m}", min(m) > 0)
# P.G((I-J)X+) + Q0.G(X-) as a polynomial in the free data: norms, h,k,x,y and D0
def value(ai, bi, pi, aj, bj, pj, h, k, x, y):
    # Y_i=(Bf_i,Cf_i,Bf_i+Cf_i-f_i), Y'_j=(Cf_j,Bf_j,Cf_j+Bf_j-f_j); squares ai=|Bf_i|^2, bi=|Cf_i|^2; aj=|Cf_j|^2, bj=|Bf_j|^2
    N1, N2 = (ai, bi, pi-ai-bi), (aj, bj, pj-aj-bj); M = [[h, x, h], [y, k, k], [h, k, h+k-x-y]]; s = 0; D0 = pi+pj
    for r in range(3):
        for c in range(3):
            same = (N1[r]+N2[r] if r == c else 0); cr = M[r][c]+M[c][r]
            s += P[r][c]*(same+cr-D0*D0)+Q0[r][c]*(same-cr)
    return s
rnd = random.Random(1)
T("P.G((I-J)X+)+Q0.G(X-) = 736(D+6h-45D^2/8) on random data", all(value(*v) == 736*(v[2]+v[5]+6*v[6]-F(45, 8)*(v[2]+v[5])**2)
  for v in ([F(rnd.randint(-9, 9), rnd.randint(1, 7)) for _ in range(10)] for _ in range(200))))
T("8/45-2D+45D^2/8 = 45/8 (D-8/45)^2", all(F(8, 45)-2*D+F(45, 8)*D*D == F(45, 8)*(D-F(8, 45))**2 for D in (F(0), F(1), F(2, 7))))
T("row 16f-9(l+j)+54 path = 90(8/45-p_i-p_j+6h) with t=10p, path=10h", (90*F(8, 45), F(90, 10), F(540, 10)) == (16, 9, 54))
a, m = 11, 10
T("rank cut at (11;10,10): 10/9", F((a-m)*(m-1)+(m-9)**2, m-1) == F(10, 9))
# fourth moment: (s^2-1/4)^2+W/2 <= 9t/4 at the four corners, as polynomials in s
def pm(p, q):
    r = [F(0)]*(len(p)+len(q)-1)
    for i, u in enumerate(p):
        for j, v in enumerate(q): r[i+j] += u*v
    return r
def ad(*ps): n = max(map(len, ps)); return [sum((F(p[i]) for p in ps if i < len(p)), F(0)) for i in range(n)]
sq = pm([F(-1, 4), 0, 1], [F(-1, 4), 0, 1])
for pp, pmn, slack in ((0, 0, None), (0, 1, None), (1, 0, None), (1, 1, [0, 0, F(11, 2), 0, -1])):
    t = ad([F(1, 4)], [0, pp, pp], [0, -pmn, pmn]); W = [(pp+pmn-1)*x for x in (1, 0, -1)]
    diff = ad([F(9, 4)*x for x in t], [-x for x in sq], [-F(1, 2)*x for x in W])
    vals = [sum(c*F(i, 200)**k for k, c in enumerate(diff)) for i in range(201)]
    T(f"corner ({pp},{pmn}): slack >= 0 on a grid, min {float(min(vals)):.4g}"+("; equals s^2(11/2-s^2)" if slack else ""), min(vals) >= 0 and (slack is None or not any(ad(diff, [-x for x in slack]))))
# operator identities with exact rational projections sharing psi (no support condition, trace tau kept)
Q = F
def inv(M):
    n = len(M); M = [list(map(Q, r))+[Q(i == k) for k in range(n)] for i, r in enumerate(M)]
    for c in range(n):
        k = next(r for r in range(c, n) if M[r][c]); M[c], M[k] = M[k], M[c]; d = M[c][c]; M[c] = [x/d for x in M[c]]
        for r in range(n):
            if r != c and M[r][c]: t = M[r][c]; M[r] = [x-t*y for x, y in zip(M[r], M[c])]
    return [r[n:] for r in M]
def mm(*Ms):
    X = Ms[0]
    for Y in Ms[1:]: X = [[sum(x*y for x, y in zip(r, c)) for c in zip(*Y)] for r in X]
    return X
def li(*cs):  # linear combination (c,M),...
    n = len(cs[0][1]); return [[sum(c*M[i][k] for c, M in cs) for k in range(n)] for i in range(n)]
def proj(X): Xt = [list(r) for r in zip(*X)]; return mm(X, inv(mm(Xt, X)), Xt)
tr = lambda X: sum(X[i][i] for i in range(len(X)))
n = 7; I = [[Q(i == k) for k in range(n)] for i in range(n)]
rn = lambda r: proj([[rnd.randint(-3, 3) for _ in range(r)] for _ in range(n)])
A, B, C = rn(3), rn(3), rn(4)
E = li((1, A), (1, B), (1, C), (-Q(3, 2), I))
T("ABA-A/4+AE^2A = AEBA+ABEA", li((1, mm(A, B, A)), (-Q(1, 4), A), (1, mm(A, E, E, A))) == li((1, mm(A, E, B, A)), (1, mm(A, B, E, A))))
D = mm(A, li((1, I), (2, C)), B); T("2AEB = A(I+2C)B", li((2, mm(A, E, B))) == D)
Sx = li((2, A), (2, B), (2, C), (-3, I)); T0 = mm(Sx, Sx)
T("BT0A = -3BA+4B(AB+AC+CB)A", mm(B, T0, A) == li((-3, mm(B, A)), (4, mm(B, A, B, A)), (4, mm(B, A, C, A)), (4, mm(B, C, B, A))))
T("AT0A = A+4A(BC+CB)A", mm(A, T0, A) == li((1, A), (4, mm(A, B, C, A)), (4, mm(A, C, B, A))))
Fm = li((1, A), (1, B), (1, C)); trip = list(itertools.permutations((A, B, C)))
Qs = sum(tr(mm(X, Y)) for X, Y, Z in trip); Ds = sum(tr(mm(X, Y, X, Y)) for X, Y, Z in trip); Cs = sum(tr(mm(X, Y, X, Z)) for X, Y, Z in trip)
X52 = sum(tr(mm(X, Y, Z, Y, Z)) for X, Y, Z in trip); tau = tr(mm(A, B, C))
lhs = tr(mm(Fm, T0, T0)); base = tr(Fm)+16*Qs-16*Ds-32*Cs+80*X52
T("tr F(2F-3)^4 = N+16Q-16D*-32C*+80(2X5)-48 tr(ABC), exactly", lhs == base-48*tau)
print("ALL", all(OK), len(OK))
