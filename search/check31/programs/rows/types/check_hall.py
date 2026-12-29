"""Own check of the four matrices behind strict expansion (SHIFTED_HALL.md).

M is read with the documented order of multipliers.  Then, independently of that order:
 (a) M - 2 s W lies in the linear span of the own list of vanishing forms (exact, over the rationals via a
     vector of the null space of the relations: all symmetric G in the solution space give tr(MG)=2 s W(G));
 (b) M is positive definite (own exact LDL^T with fractions).
"""
import json
from fractions import Fraction as F
from itertools import combinations
import random

R = "../../../../unequal/shifted_hall.json"
P = (1 << 61) - 1


def read(rec):
    m, contacts, scale = rec["m"], rec["contacts"], rec["scale"]
    w = iter(rec["coef"])
    nr = 2 ** m
    n = nr + m
    N = 1 + 3 * n
    M = [[0] * N for _ in range(N)]
    f = [1 + 3 * i for i in range(n)]
    p = [2 + 3 * i for i in range(n)]
    t = [3 + 3 * i for i in range(n)]

    def up(u, v, k):
        M[u][v] += k
        M[v][u] += k

    def z(u, v, a=None, b=None):
        k = next(w)
        up(u, v, k)
        if a is not None:
            up(a, b, -k)

    up(0, 0, scale * m)
    for i in range(nr):
        up(f[i], f[i], -scale * (8 + m))
        for j in range(nr):
            up(p[i], t[j], 8 * scale)
    for i in range(n):
        for v in (f, p, t):
            z(0, v[i], f[i], f[i])
        z(p[i], t[i])
        for j in range(n):
            z(f[i], p[j], p[i], p[j])
            if (i < nr) == (j < nr):
                z(f[i], t[j], t[i], t[j])
                if i < j:
                    z(f[i], f[j])
            else:
                z(f[i], t[j], f[i], f[j])
    for i in range(nr):
        if i < nr - 1:
            k = next(w)
            up(f[i], f[i], k)
            for j in range(nr, n):
                up(f[i], f[j], -k)
        for h in range(m):
            j = nr + h
            if i == nr - 1:
                if h < contacts:
                    z(p[i], p[j])
                elif contacts == 1:
                    z(f[i], f[j])
            elif (i + 1) >> h & 1:
                z(p[i], p[j])
            else:
                z(f[i], f[j])
    assert next(w, None) is None
    return m, contacts, scale, M


def relations(m, contacts):
    """Own list of vanishing real symmetric forms, as dictionaries {(u,v):coefficient}, u<=v, meaning the bracket."""
    nr, n = 2 ** m, 2 ** m + m
    f = [1 + 3 * i for i in range(n)]
    p = [2 + 3 * i for i in range(n)]
    t = [3 + 3 * i for i in range(n)]
    row = [i < nr for i in range(n)]
    out = []

    def rel(*terms):
        d = {}
        for u, v, c in terms:
            k = (min(u, v), max(u, v))
            d[k] = d.get(k, 0) + c
        out.append(d)

    for x in range(n):
        for v in (f, p, t):
            rel((0, v[x], 1), (f[x], f[x], -1))          # state
        rel((p[x], t[x], 1))                              # two lists of x are a zero rectangle
        for y in range(n):
            rel((f[x], p[y], 1), (p[x], p[y], -1))        # third projection
            if row[x] == row[y]:
                rel((f[x], t[y], 1), (t[x], t[y], -1))    # common opposite projection
                if x != y:
                    rel((f[x], f[y], 1))                  # orthogonal events of one context
            else:
                rel((f[x], t[y], 1), (f[x], f[y], -1))    # T_y = projection onto the context of x
    for i in range(nr - 1):                               # confinement of the grouped rows to U
        rel((f[i], f[i], 1), *[(f[i], f[j], -1) for j in range(nr, n)])
        for h in range(m):
            j = nr + h
            if (i + 1) >> h & 1:
                rel((p[i], p[j], 1))
            else:
                rel((f[i], f[j], 1))
    z = nr - 1
    for h in range(m):
        j = nr + h
        if contacts == 1:
            rel((p[z], p[j], 1)) if h == 0 else rel((f[z], f[j], 1))
        elif h < 2:
            rel((p[z], p[j], 1))
    return out


def in_span(target, rels):
    """Exact membership by elimination over the rationals (sparse)."""
    piv = {}

    def reduce(d):
        d = {k: F(v) for k, v in d.items() if v}
        while d:
            k = min(d)
            if k not in piv:
                return d
            c = d[k]
            for a, b in piv[k].items():
                d[a] = d.get(a, 0) - c * b
                if not d[a]:
                    del d[a]
        return d

    # Gaussian elimination with leading keys
    for r in rels:
        d = {k: F(v) for k, v in r.items() if v}
        while d:
            k = min(d)
            if k in piv:
                c = d[k]
                for a, b in piv[k].items():
                    d[a] = d.get(a, 0) - c * b
                    if not d[a]:
                        del d[a]
            else:
                c = d[k]
                piv[k] = {a: b / c for a, b in d.items()}
                break
    return reduce(target)


def pd(M):
    n = len(M)
    A = [[F(x) for x in row] for row in M]
    for k in range(n):
        if A[k][k] <= 0:
            return False
        for i in range(k + 1, n):
            c = A[i][k] / A[k][k]
            if c:
                for j in range(k, n):
                    A[i][j] -= c * A[k][j]
    return True


for rec in json.load(open(R)):
    m, contacts, s, M = read(rec)
    N = len(M)
    assert all(M[i][j] == M[j][i] for i in range(N) for j in range(N))
    nr = 2 ** m
    # target = tr(M G) - 2 s W(G) as brackets, W = m*[psi,psi] - (8+m) sum q_i + 8 sum [P_i,T_j]
    d = {}
    for i in range(N):
        for j in range(i, N):
            c = M[i][j] * (1 if i == j else 2)
            if c:
                d[i, j] = d.get((i, j), 0) + c
    def sub(u, v, c):
        k = (min(u, v), max(u, v))
        d[k] = d.get(k, 0) - c
    sub(0, 0, 2 * s * m)
    for i in range(nr):
        sub(1 + 3 * i, 1 + 3 * i, -2 * s * (8 + m))
        for j in range(nr):
            sub(2 + 3 * i, 3 + 3 * j, 16 * s)
    rest = in_span(d, relations(m, contacts))
    print("m", m, "contacts", contacts, "order", N, "residual terms", len(rest), "positive definite", pd(M), flush=True)
