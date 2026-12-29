"""T2, exact certificate: x,y in a ten (any sizes in fact), each with exactly one private neighbour in each other context => p_x+p_y < 37/200.
Groups: A: x, y, rest; B and C: private neighbour of x, private neighbour of y, common neighbours, the others.
Nodes n(i,i) = f_i (sum of the weighted events of group i) and n(i,g) = R_g f_i, R_g = projection onto the span of group g, for pairs with
possible contacts.  Real parts of inner products.  Rules
 R1 spans of g,h orthogonal (same context, or no contact possible)  -> 0
 R2 u in span g: <u,f_j> = <u,R_g f_j>
 R3 i a single event: <R_g f_i, R_h f_i> = 0 for g != h (triangle freedom)
 R4 f_g = sum_{i in context c} R_g f_i for each context c != ctx(g)      R5 masses of a context sum to one
No probability cap, no group size of the rest is used."""
import numpy as np, scipy.sparse as sp, json, sys, time
from fractions import Fraction as F
names = ['x', 'y', 'a', 'b1', 'b2', 'b3', 'b0', 'c1', 'c2', 'c3', 'c0']; ctx = [0] * 3 + [1] * 4 + [2] * 4
mask = {'x': 1, 'y': 2, 'b1': 1, 'b2': 2, 'b3': 3, 'b0': 0, 'c1': 1, 'c2': 2, 'c3': 3, 'c0': 0}; single = {'x', 'y', 'b1', 'b2', 'c1', 'c2'}
def adj(i, j):
    if ctx[i] == ctx[j]: return False
    if ctx[i] > ctx[j]: i, j = j, i
    a, b = names[i], names[j]
    if a == 'a': return True
    if ctx[i] == 0: return bool(mask[a] & mask[b])
    return not mask[a] & mask[b]
n = len(names); nodes = [(i, i) for i in range(n)] + [(i, g) for i in range(n) for g in range(n) if adj(i, g)]; ix = {v: k for k, v in enumerate(nodes)}; N = len(nodes)
par = {}
def find(e):
    par.setdefault(e, e)
    while par[e] != e: par[e] = par[par[e]]; e = par[e]
    return e
def key(a, b): return (min(a, b), max(a, b))
def join(e, f): par[find(e)] = find(f)
zero = set()
for a, (i, g) in enumerate(nodes):
    for b in range(a, N):
        j, h = nodes[b]; e = key(a, b); find(e)
        if g != h and not adj(g, h): zero.add(e)                                                   # R1
        elif i == j and g != h and i != g and i != h and names[i] in single: zero.add(e)              # R3
for a, (i, g) in enumerate(nodes):                                                                 # R2
    for j in range(n):
        if (j, g) in ix and j != g: join(key(a, ix[j, j]), key(a, ix[j, g]))
Z0 = {find(e) for e in zero}; cls = {}
def var(a, b):
    r = find(key(a, b)); return None if r in Z0 else cls.setdefault(r, len(cls))
X = {(a, b): var(a, b) for a in range(N) for b in range(a, N)}; m = len(cls)
eqs = []
for a in range(N):                                                                                 # R4
    for g in range(n):
        for c in range(3):
            if c == ctx[g]: continue
            r = {}
            def add(v, s):
                if v is not None: r[v] = r.get(v, 0) + s
            add(X[key(a, ix[g, g])], -1)
            for i in range(n):
                if ctx[i] == c and (i, g) in ix: add(X[key(a, ix[i, g])], 1)
            r = {k: v for k, v in r.items() if v}
            if r: eqs.append((r, 0))
for c in range(3): eqs.append(({X[i, i]: 1 for i in range(n) if ctx[i] == c}, 1))                    # R5
eqs = [(dict(k), b) for k, b in {(tuple(sorted(r.items())), b) for r, b in eqs}]; obj = {X[0, 0]: 1, X[1, 1]: 1}
print('nodes', N, 'variables', m, 'equations', len(eqs))
def solve():
    import clarabel
    A = sp.lil_matrix((len(eqs), m)); b = np.zeros(len(eqs))
    for k, (r, s) in enumerate(eqs):
        for v, t in r.items(): A[k, v] = t
        b[k] = s
    # remove dependent equations
    from scipy.linalg import qr
    _, R, P = qr(A.toarray().T, mode='economic', pivoting=True); rk = int((np.abs(np.diag(R)) > 1e-9).sum()); keep = sorted(P[:rk])
    T = N * (N + 1) // 2; G = sp.lil_matrix((T, m)); s2 = np.sqrt(2); pos = {}; k = 0
    for c in range(N):
        for i in range(c + 1):
            pos[i, c] = k; v = X[i, c]
            if v is not None: G[k, v] = -(1 if i == c else s2)
            k += 1
    q = np.zeros(m)
    for v, t in obj.items(): q[v] = -t
    st = clarabel.DefaultSettings(); st.verbose = False; st.max_threads = 1; st.time_limit = 85
    s = clarabel.DefaultSolver(sp.csc_matrix((m, m)), q, sp.vstack([A.tocsr()[keep], G]).tocsc(), np.r_[b[keep], np.zeros(T)], [clarabel.ZeroConeT(rk), clarabel.PSDTriangleConeT(N)], st).solve()
    z = np.array(s.z); mu = np.zeros(len(eqs)); mu[keep] = z[:rk]; Y = np.zeros((N, N))
    for (i, c), k in pos.items(): Y[i, c] = Y[c, i] = z[rk + k] / (1 if i == c else s2)
    return str(s.status), -s.obj_val, mu, Y
def posdef(M):
    a = [r[:] for r in M]; last = 1; nn = len(a)
    for k in range(nn):
        p = a[k][k]
        if p <= 0: return False
        for i in range(k + 1, nn):
            f = a[i][k]
            for j in range(k + 1, nn): a[i][j] = (a[i][j] * p - f * a[k][j]) // last
        last = p
    return True
def check(Yi, mui, D, target):
    """T = <Y,X> - mu.(A v - b) + (p_x+p_y - target) >= 0 for a configuration with p_x+p_y >= target; every Gram entry has modulus <= 1"""
    assert posdef(Yi)
    r = {}; c = -target * D
    for a in range(N):
        for b in range(a, N):
            v = X[a, b]
            if v is not None: r[v] = r.get(v, 0) + Yi[a][b] * (1 if a == b else 2)
    for (e, s), t in zip(eqs, mui):
        c += t * s
        for v, k in e.items(): r[v] = r.get(v, 0) - t * k
    for v, k in obj.items(): r[v] = r.get(v, 0) + k * D
    return F(c) / D, F(sum(map(abs, r.values()))) / D
if __name__ == '__main__' and sys.argv[1:] == ['check']:
    J = json.load(open('t2_cert.json')); c, s = check(J['Y'], J['mu'], J['D'], F(37, 200)); print('stored certificate: constant', float(c), 'sum of residuals', float(s), 'contradiction', c + s < 0); assert c + s < 0
elif __name__ == '__main__':
    t = time.time(); st, val, mu, Y = solve(); print(st, 'optimum', val, 'time', round(time.time() - t, 1), flush=True)
    D = 10 ** 8; eps = 2 * 10 ** 2
    Yi = [[int(round(Y[a, b] * D)) for b in range(N)] for a in range(N)]
    for a in range(N): Yi[a][a] += eps
    mui = [int(round(x * D)) for x in mu]
    c, s = check(Yi, mui, D, F(37, 200)); print('constant', float(c), 'sum of residuals', float(s), 'contradiction', c + s < 0, 'time', round(time.time() - t, 1)); assert c + s < 0
    json.dump({'D': D, 'Y': Yi, 'mu': mui}, open('t2_cert.json', 'w'))
