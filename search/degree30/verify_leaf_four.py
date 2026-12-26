"""Integer certificates for a singleton with four neighbours on the other side."""
from model import Form, System, total
from itertools import product, combinations_with_replacement
from verify import residual
from pathlib import Path
import gzip
import json
zero = Form()
# The six groups are b, R, D, L, T, P, with the first three in B.
Y = ((0, 1, 2), (3, 4, 5))
A = (0, 1, 2, 3, 4, 5)
# Column numbers 0,1,2,3,4,5 stand for the state, x, u, v, w, b.
F = ((1, 2), (2,), (), (1, 2), (1,), (5,))

def mats(g):
    """Fixed columns present on group g, including the state at index zero."""
    return [0] + list(F[g])

def masks(g, flags):
    return [0] if not g else [0, 1, 2] + ([3] if flags[g // 3] else [])

def marks(g, m):
    """Add the projected v and w for the contact bits in mask m."""
    return mats(g) + ([3] if m & 1 else []) + ([4] if m & 2 else [])

def flip(c):
    return 7 - c if c in (3, 4) else c

def swap(m):
    return (0, 2, 1, 3)[m]

def reflect(l):
    return (-1, 0, flip(l[2])) if l[0] < 0 else (l[0], swap(l[1]), flip(l[2]))

def op(g, h):
    return g // 3 != h // 3

def allowed(g, h):
    """The groups are on opposite sides and share neither x nor u."""
    return op(g, h) and (not any((x in (1, 2) and x in F[h] for x in F[g])))

def pairs(L):
    return combinations_with_replacement(L, 2)

def matrix(n):
    return [[zero] * n for _ in range(n)]

def submatrix(L, H):
    return [[total((a * b * H(i, j) for a, i in d for b, j in e)) for d in L] for e in L]

def tag(c):
    return (-1, 0, c)
psi = tag(0)
bb = (0, 0, 0)

def sym(m, a, c):
    return min((m, *sorted((a, c))), (swap(m), *sorted((flip(a), flip(c)))))

def inner(X, Y, H):
    return total((H(x, y) for x in X for y in Y))

class PairGram:
    """Gram sums for ordered pairs v, w in V, grouped by the two common-neighbour flags."""

    def __init__(pair, model, flags):
        pair.flags = flags

        def var(*key):
            return model.var('row', flags, *key)
        pair.r = r = var('r')
        model.pos.append(r)
        pair.t = t = [9 * r] + [var('t', i) for i in [1, 2, 3, 3]]
        model.pos.extend([9 * r - 25 * t[1], 44 * t[1] - 3 * r, r - t[2], r - t[3], total(t[1:]) - 3 * r])
        if not any(flags):
            model.pos.append(9 * r - 10 * t[3])
        L = pair.labels = [tag(k) for k in range(5)]
        C = pair.cells = [(g, m) for g in A for m in masks(g, flags)]
        pair.h = {}
        pair.n = {}
        for g, m in C:
            acts = marks(g, m)
            L.extend(((g, m, c) for c in acts))
            for a, b in pairs(acts):
                pair.h[g, m, a, b] = pair.h[g, m, b, a] = var('h', g, *sym(m, a, b))
            M = pair.h[g, m, 0, 0]
            if g == 0:
                n = r
                model.pos.extend([r - M, 44 * M - 3 * r, M - t[1]])
                model.eq.append(t[1] - pair.h[0, 0, 0, 1])
            else:
                n = var('n', g, min(m, swap(m)))
                model.pos.extend([n, model.N[g] * r - n, 44 * M - 3 * n, n - M, M - n + r])
            pair.n[g, m] = n
        for g in A:
            model.eq.append(total((pair.n[z, m] for z, m in C if g == z)) - model.N[g] * r)

        def h(g, m, c, d):
            return pair.h.get((g, m, c, d), zero)

        def H(l, k):
            a, b, c = l
            g, m, d = k
            if a < 0 and g < 0:
                return t[max(c, d)] if c * d == 0 or c == d else zero
            if a > g:
                return H(k, l)
            if a < 0:
                return h(g, m, c, d)
            if a == g:
                return h(g, m, c, d) if b == m else zero
            if not allowed(a, g) or b & m:
                return zero
            if a == 0 and c == 0 and (g == 5):
                return h(g, m, 5, d)
            return var('mix', *min((l, k), (reflect(l), reflect(k))))
        pair.H = H
        for l in L:
            model.eq.append(H(l, bb) - H(l, (0, 0, 1)) - H(l, (0, 0, 2)))
        model.pos.append(5 * t[1] - 4 * H((0, 0, 1), (0, 0, 1)) - H(bb, bb))
        Z = {}
        for y, grp in enumerate(Y):
            for l in L:
                model.eq.append(total((H(l, (g, m, 0)) for g, m in C if g in grp)) - H(l, psi))
            for c in [1, 2, 3, 4]:
                Z[c - 1, y] = [(g, m, c) for g, m in C if g in grp and c in marks(g, m)]
            varcommon = total((pair.n[g, m] for g, m in C if g in grp and m == 3))
            f = flags[y]
            if f:
                model.pos.append(varcommon - r)
            cnt = total((pair.n[g, m] for g, m in C if g in grp and m & 1))
            model.pos.extend([cnt - (3 - y) * r, (7 - y) * r - cnt, cnt - varcommon - r])
        model.pos.append(total((pair.n[g, m] for g, m in C if g == 5 and m & 1)) - r)
        T = [[x for c in range(4) for x in Z[c, y]] for y in (0, 1)]
        model.pos.append(5 * (9 * r - total(t[1:])) - 8 * (9 * r - 2 * total(t[1:]) + inner(*T, H)))
        # Take sums and differences under v/w exchange.
        plus = []
        minus = []
        for l in L:
            if l in ((2, 0, 0), (4, 0, 0), (0, 0, 2)):
                continue
            k = reflect(l)
            if k == l:
                plus.append([(1, l)])
            elif k < l:
                continue
            else:
                plus.append([(1, l), (1, k)])
                minus.append([(1, l), (-1, k)])
        model.blocks.extend([submatrix(plus, H), submatrix(minus, H)])

class LeafFour(System):
    """A singleton with two neighbours in reverse and h neighbours on the other side."""

    def __init__(model, m, r, k=None, h=4):
        super().__init__()
        model.N = [1, r, 9 - r, m, h - m, 10 - h]
        model.t = [model.var('t', g) for g in A]
        model.x = model.var('x')
        model.u = model.var('u')
        model.pos.extend([9 * model.one - 25 * model.x, 44 * model.x - 3 * model.one, model.one - model.u, model.x + model.u - model.one, model.t[0] - model.x, 4 * model.x - model.t[0]])
        for g in A:
            model.pos.extend([model.N[g] * model.one - model.t[g], 44 * model.t[g] - 3 * model.N[g] * model.one])
        for grp in Y:
            model.eq.append(total((model.t[g] for g in grp)) - 9 * model.one)
        model.tables = {g: model.table(g) for g in A}
        for grp in Y:
            for i, t in [(1, model.x), (2, model.u)]:
                model.eq.append(total((H[i, 0] for g in grp if i in F[g] for n, H, E in model.tables[g].values())) - t)
        model.eq.append(total((H[5, 0] for n, H, E in model.tables[5].values())) - model.t[0])
        model.rows = [PairGram(model, p) for p in product(range(2), repeat=2)]
        model.match()
        model.agg()
        model.deep()
        model.caps()
        model.split()
        if k is not None:
            model.force(k)
        model.eq = [f for f in model.eq if any(f.values())]
        model.pos = [f for f in model.pos if any(f.values())]

    def table(model, g):
        """Group each middle event by its degree k towards V."""
        tab = {}
        d = sum((l in (1, 2) for l in F[g]))
        for k in [0] if g == 0 else range(9):
            if not 1 <= d + k <= 8:
                continue
            if g == 4 and (not k):
                continue

            def var(*a):
                return model.var('tab', g, k, *a)
            n = model.one if not g else var('n')
            H = {}
            for i, j in pairs(mats(g)):
                H[i, j] = H[j, i] = var(i, j)
            H[3, 3] = total(((1 if i == 0 else -1) * (1 if j == 0 else -1) * H[i, j] for i in [0, 1, 2] if i in mats(g) for j in [0, 1, 2] if j in mats(g)))
            for i in mats(g):
                H[3, i] = H[i, 3] = H[i, 0] - total((H[i, j] for j in F[g] if j < 3))
            if k == 0:
                for i in mats(g):
                    model.eq.append(H[3, i])
            E = H[3, 3] if k <= 1 else var('E')
            if k > 1:
                model.pos.append(k * E - H[3, 3])
            t = H[0, 0]
            if len(mats(g)) > 1:
                model.blocks.append([[H[i, j] for i in mats(g)] for j in mats(g)])
            model.pos.extend([n - t, 44 * t - 3 * n, n - E - total((H[i, i] for i in F[g] if i < 3))])
            if k + d == 1:
                model.pos.append(9 * n - 25 * t)
            if k + d == 2:
                model.pos.append(14 * n - 15 * t)
            if k + d > 4:
                model.pos.append((k + d - 1) * (10 - k - d) * n - (9 + 3 * (k + d - 1)) * t)
            if g in (0, 3, 4):
                model.pos.append(9 * n - 25 * H[1, 1])
            tab[k] = (n, H, E)
        model.eq.append(total((n for n, _, _ in tab.values())) - model.N[g] * model.one)
        model.eq.append(total((H[0, 0] for _, H, _ in tab.values())) - model.t[g])
        return tab

    def match(model):
        """Count each cell through all ordered choices in V, excluding the diagonal."""
        rows = model.rows
        model.eq.append(total((pair.r for pair in rows)) - 56 * model.one)
        for i, t in [(1, model.x), (2, model.u), (3, 9 * model.one - model.x - model.u)]:
            model.eq.append(total((pair.t[i] for pair in rows)) - (7 if i == 3 else 56) * t)
        for g in A:
            for m in [0] if not g else [0, 1, 3]:

                def mult(k):
                    return {0: (8 - k) * (7 - k), 1: k * (8 - k), 3: k * (k - 1)}[m]

                def via(func):
                    return total((func(k, *row) for k, row in model.tables[g].items()))
                model.eq.append(total((pair.n.get((g, m), zero) for pair in rows)) - via(lambda k, n, H, E: mult(k) * n))
                for a, b in pairs(marks(g, m)):

                    def val(k, n, H, E):
                        if a in (3, 4) and b in (3, 4):
                            return H[3, 3] - E if a != b else (k - 1 if m == 3 else 8 - k) * E
                        if a in (3, 4) or b in (3, 4):
                            return (k - 1 if m == 3 else 8 - k) * H[3, b if a in (3, 4) else a]
                        return mult(k) * H[a, b]
                    model.eq.append(total((pair.h.get((g, m, a, b), zero) for pair in rows)) - via(val))

    def agg(model):
        """Unweighted and degree-weighted sums of the fixed projections."""
        L = [(g, l, c) for g in A for l in ([0, 1] if g else [0]) for c in mats(g)]

        def val(x, y):
            g, l, c = x
            h, m, z = y
            if g == h:
                return total(((1 if l + m == 0 else k ** (l + m)) * H[c, z] for k, (n, H, E) in model.tables[g].items()))
            if not allowed(g, h):
                return zero
            return model.var('agg', x, y)
        G = {}
        for x, y in pairs(L):
            G[x, y] = G[y, x] = val(x, y)
        model.G = G

        def positions(pair, l, k):
            g, m, c = l
            return [(g, a, c) for y, a in pair.cells if y == g and (not m or a & k)]
        for x, y in pairs(L):
            g, l, c = x
            h, m, z = y
            if not allowed(g, h):
                continue
            w = 1 if l == m == 1 else 7 if l or m else 56
            model.eq.append(total((inner(positions(pair, x, 1), positions(pair, y, 2), pair.H) for pair in model.rows)) - w * G[x, y])
        for l in L:
            model.eq.append(total((G[l, (g, 0, 0)] for g in Y[0])) - total((G[l, (g, 0, 0)] for g in Y[1])))
        keep = [x for x in L if x != (5, 0, 0)]
        model.blocks.append([[G[x, y] for x in keep] for y in keep])

    def deep(model):
        """Project the opposite group sums again and apply contraction at four thresholds."""
        model.saved = {}
        for y, grp in enumerate(Y):
            opp = Y[1 - y]
            cols = [(h, c) for h in opp for c in mats(h)]
            for g in grp:
                rr = {}
                for k, (n, H, E) in model.tables[g].items():

                    def var(*tag):
                        return model.var('new', g, k, *tag)
                    act = [(h, c) for h, c in cols if allowed(h, g)]
                    I = mats(g)
                    L = {(i, t): zero for i in I for t in cols}
                    Q = {(t, u): zero for t in cols for u in cols}
                    for i in I:
                        for t in act:
                            L[i, t] = var('L', i, t)
                    for t, u in pairs(act):
                        Q[t, u] = Q[u, t] = var('Q', t, u)
                    for i in I:
                        model.eq.append(total((L[i, t] for t in act if t[1] == 0)) - H[i, 0])
                    for i in act:
                        model.eq.append(total((Q[i, t] for t in act if t[1] == 0)) - L[0, i])
                    if not act:
                        raise ValueError(g)
                    rest = act[1:]
                    if rest:
                        model.blocks.append([[H[i, j] for j in I] + [L[i, t] for t in rest] for i in I] + [[L[i, t] for i in I] + [Q[t, u] for u in rest] for t in rest])
                    rr[k] = (L, Q)
                    if k == 8:
                        for h in opp:
                            for i in I:
                                model.eq.append(L[i, (h, 0)] - total((L[i, (h, c)] for c in F[h] if c in (1, 2))))
                            for i in act:
                                model.eq.append(Q[i, (h, 0)] - total((Q[i, (h, c)] for c in F[h] if c in (1, 2))))
                    t = H[0, 0]
                    M = [zero, var('MX'), var('MU'), var('MV') if k else zero]
                    Z = 9 * n - total(M)
                    model.pos.extend([9 * n - 25 * M[1], 44 * M[1] - 3 * n, n - M[2], M[1] + M[2] - n, k * n - M[3], (8 - k) * n - Z])
                    for i, m in [(1, model.x), (2, model.u)]:
                        a = model.N[g] * model.one - n
                        res = model.N[g] * m - M[i]
                        if i == 1:
                            model.pos.extend([9 * a - 25 * res, 44 * res - 3 * a])
                        else:
                            model.pos.extend([a - res, 25 * res - 16 * a])
                    if k == 8:
                        model.eq.append(Z)
                    if k < 8:
                        model.pos.append(25 * Z - (25 * (8 - k) - 9) * n)
                    if k:
                        model.pos.append(25 * M[3] - (25 * k - 9) * n)
                    model.saved[g, k] = (M, L, Q)
                    R = [zero] + [total((L[0, (h, c)] for h in opp if c in F[h])) for c in [1, 2]]
                    R.append(t - total(R))
                    # V_z against x, u, the two V-cell sums and the neighbour projection.
                    B = matrix(6)
                    B[0][0] = t
                    for i in [1, 2]:
                        B[0][i] = B[i][0] = H[0, i] if i in I else 2 * R[i]
                        B[i][i] = M[i]
                        if i in I:
                            model.pos.append(M[i] - H[i, i])
                    if k:
                        B[3][3] = M[3]
                        B[0][3] = B[3][0] = B[4][3] = B[3][4] = H[0, 3]
                        Fv = var('F')
                        B[0][4] = B[4][0] = B[4][4] = Fv
                        model.pos.extend([n - t - E + Fv, k * n - M[3] + E - Fv])
                    if k < 8:
                        B[0][5] = B[5][0] = 2 * R[3]
                        B[5][5] = Z
                    ii = [0, 1, 2] + ([3, 4] if k else []) + ([5] if k < 8 else [])
                    model.blocks.append([[B[i][j] for j in ii] for i in ii])
                for i, m in [(1, model.x), (2, model.u)]:
                    model.eq.append(total((model.saved[g, k][0][i] for k in rr)) - model.N[g] * m)
                for i in mats(g):
                    for h, c in cols:
                        if not allowed(g, h):
                            continue
                        for p in [0, 1] if g else [0]:
                            model.eq.append(total(((k if p else 1) * L[i, (h, c)] for k, (L, Q) in rr.items())) - model.G[(g, p, i), (h, 0, c)])
            # The threshold contraction applies also at k0=0.
            for k0 in (0, 5, 7, 8):

                def entry(t, u):
                    h, i = t
                    l, j = u
                    z = total((H[i, j] for d, (n, H, E) in model.tables[h].items() if d + k0 <= 8)) if h == l else zero
                    return z - total((Q[t, u] for (g, k), (M, L, Q) in model.saved.items() if g in grp and k >= k0))
                model.blocks.append([[entry(t, u) for t in cols] for u in cols])

    def caps(model):
        """Apply bounds on the masses of x, b, P and the deficit of V in thousandths."""
        limits = ((68, 360), (68, 708), (0, 1000), (0, 360))
        model.limits = limits
        a, b, p, d = limits
        for z, bnd in zip([model.x, model.t[0], model.t[5] - (model.N[5] - 1) * model.one, model.x + model.u - model.one], limits):
            model.interval(model.one, z, bnd)
        defect = [1000 - b[0], b[1], b[1], p[1], p[1], 1000 - p[0]]
        for g, tab in model.tables.items():
            for k, (n, H, E) in tab.items():
                model.pos.append(1000 * H[0, 0] - (1000 - defect[g]) * n)
                M = model.saved[g, k][0]
                model.interval(n, M[1], a)
                model.interval(n, M[1] + M[2] - n, d)
                model.pos.extend([(d[1] - k * 1000) * n + 1000 * M[3], (d[1] - (8 - k) * 1000) * n + 1000 * (9 * n - total(M))])
        for pair in model.rows:
            z = pair.r
            T = pair.t
            model.interval(z, T[1], a)
            model.interval(z, pair.H(bb, bb), b)
            model.interval(z, T[1] + T[2] - z, d)
            model.interval(z, total((pair.H(l, l) for l in pair.labels if l[0] == 5 and l[2] == 0)) - (model.N[5] - 1) * z, p)
            for (g, m), N in pair.n.items():
                model.pos.append(defect[g] * z - 1000 * (N - pair.h[g, m, 0, 0]))

    def interval(model, r, z, b):
        model.pos.extend([1000 * z - b[0] * r, b[1] * r - 1000 * z])

    def split(model):
        """Select one v and condition on contacts with R, L and T."""
        a, b, p, d = model.limits
        defect = [1000 - b[0], b[1], b[1], p[1], p[1], 1000 - p[0]]
        states = []
        for R, L, T in product([0, 1], repeat=3):
            if R and T and (model.N[4] == 1):
                continue
            lo = [0, R, max(1, 3 - R * model.N[1]), L, T, max(1, 2 - L * model.N[3] - T * model.N[4])]
            hi = [0, R * model.N[1], model.N[2], L * (model.N[3] - 1), T * (model.N[4] - R), model.N[5]]
            if any((t < u for t, u in zip(hi, lo))):
                continue

            def var(*key):
                return model.var('single', R, L, T, *key)
            r = var('r')
            t = [9 * r] + [var('t', i) for i in [1, 2, 3]]
            model.pos.extend([r, r - t[2], r - t[3], total(t[1:]) - 2 * r])
            model.interval(r, t[1], a)
            if not R and (not L):
                model.pos.extend([9 * r - 9 * t[i] - t[5 - i] for i in [2, 3]])
            C = [(g, m) for g in A for m in (0, 1) if m and hi[g] > 0 or (not m and lo[g] < model.N[g])]
            labs = [tag(i) for i in range(4)]
            h = {}
            cnt = {}
            for g in A:
                if lo[g] == hi[g]:
                    z = lo[g] * r
                else:
                    z = var('n', g)
                    model.pos.extend([z - lo[g] * r, hi[g] * r - z])
                cnt[g] = z
            for g, m in C:
                acts = marks(g, m)
                labs.extend(((g, m, c) for c in acts))
                for i, j in pairs(acts):
                    h[g, m, i, j] = h[g, m, j, i] = var('h', g, m, i, j)
                n = cnt[g] if m else model.N[g] * r - cnt[g]
                M = h[g, m, 0, 0]
                model.pos.extend([n - M, 44 * M - 3 * n, defect[g] * r - 1000 * (n - M)])
                if g == 0:
                    model.interval(r, M, b)
            model.interval(r, total((h.get((5, m, 0, 0), zero) for m in [0, 1])) - (model.N[5] - 1) * r, p)
            model.pos.extend([cnt[1] + cnt[2] - 3 * r, cnt[3] + cnt[4] + cnt[5] - 2 * r, 9 * r - total(cnt.values())])

            def make(h, t, labs, R, L, T):

                def H(l, k):
                    a0, b0, c = l
                    g, m, d = k
                    if a0 < 0 and g < 0:
                        return t[max(c, d)] if c * d == 0 or c == d else zero
                    if a0 > g:
                        return H(k, l)
                    if a0 < 0:
                        return h.get((g, m, c, d), zero)
                    if a0 == g:
                        return h.get((g, m, c, d), zero) if b0 == m else zero
                    if not allowed(a0, g) or b0 & m:
                        return zero
                    if a0 == 0 and c == 0 and (g == 5):
                        return h.get((g, m, 5, d), zero)
                    if l not in labs or k not in labs:
                        return zero
                    return model.var('single', R, L, T, 'mix', l, k)
                return H
            H = make(h, t, labs, R, L, T)
            for l in labs:
                model.eq.append(H(l, bb) - H(l, (0, 0, 1)) - H(l, (0, 0, 2)))
            model.pos.append(5 * t[1] - 4 * H((0, 0, 1), (0, 0, 1)) - H(bb, bb))
            P = [[l for l in labs if l[0] in grp and l[2] in (1, 2, 3)] for grp in Y]
            model.pos.append(6 * (9 * r - total(t[1:])) - 8 * (9 * r - 2 * total(t[1:]) + inner(*P, H)))
            for y, grp in enumerate(Y):
                for l in labs:
                    model.eq.append(total((H(l, (g, m, 0)) for g, m in C if g in grp)) - H(l, psi))
            omit = [next(((g, m, 0) for g, m in C if g in grp and g != 0)) for grp in Y]
            idx = [l for l in labs if l not in omit and l != (0, 0, 2)]
            model.blocks.append([[H(l, k) for l in idx] for k in idx])
            states.append(((R, L, T), r, t, h, cnt, H))
        model.states = states
        model.eq.append(total((st[1] for st in states)) - 8 * model.one)
        for k in [1, 2, 3]:
            model.eq.append(7 * total((st[2][k] for st in states)) - total((pair.t[k] for pair in model.rows)))
        for g in A:
            model.eq.append(total((st[4][g] for st in states)) - total((k * n for k, (n, *_) in model.tables[g].items())))
            for m in [0, 1] if g else [0]:
                for i, j in pairs(marks(g, m)):
                    model.eq.append(7 * total((st[3].get((g, m, i, j), zero) for st in states)) - total((pair.h.get((g, l, i, j), zero) for pair in model.rows for l in [m, m + 2])))
        for g in Y[0]:
            for y in Y[1]:
                if not allowed(g, y):
                    continue
                for m in [0, 1] if g else [0]:
                    for k in [0, 1]:
                        if m and k:
                            continue
                        for a0, b0 in product(marks(g, m), marks(y, k)):
                            G = total((st[5]((g, m, a0), (y, k, b0)) for st in states))
                            Z = total((pair.H((g, u, a0), (y, v, b0)) for pair in model.rows for u in [m, m + 2] if (g, u) in pair.cells for v in [k, k + 2] if (y, v) in pair.cells))
                            model.eq.append(7 * G - Z)

    def force(model, k):
        """When T is a singleton with k neighbours in V, restrict all fixed entries to them."""
        for j, (n, H, E) in model.tables[4].items():
            model.eq.append(n - (k == j) * model.one)
        for j, (n, H, E) in model.tables[1].items():
            if j + k > 8:
                model.eq.append(n)
        states = [row for row in model.states if row[0][2]]
        model.eq.append(total((row[1] for row in states)) - k * model.one)
        roots = [tag(i) for i in [0, 1, 2]] + [(g, 0, c) for g in A for c in mats(g)]

        def items(x):
            g, m, c = x
            return [x] if g <= 0 else [x, (g, 1, c)]

        def gram(rows, x, y):
            return total((inner(items(x), items(y), row[-1]) for row in rows))
        for x, y in pairs(roots):
            model.eq.append(8 * gram(states, x, y) - k * gram(model.states, x, y))
        model.eq = [f for f in model.eq if any(f.values())]

FILE = Path(__file__).with_name('leaf_four.json.gz')


def cases():
    for m in (2, 3):
        for r in range(2, 9-m):
            for k in (range(1, 6) if (m, r) == (3, 3) else [None]):
                yield m, r, k


def check():
    with gzip.open(FILE, 'rt') as stream:
        data = json.load(stream)
    for (m, r, k), cert in zip(cases(), data, strict=True):
        model = LeafFour(m, r, k)
        c, remainder = residual(model, cert)
        upper = c + 450 * sum(abs(v) for v in remainder.values())
        if upper >= 0:
            raise ValueError(f'No separation for {m}, {r}, {k}')
        print(f'{m} {r} {k or "-"} {len(model.ids)} {len(model.blocks)} {upper}')


if __name__ == '__main__':
    check()
