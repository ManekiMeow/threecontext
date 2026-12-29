"""Literal evaluation of the claimed Gram matrices and scalar rows on a World.

Everything is computed by enumerating physical events (tuples, vectors), never from pair averages.
Labels come from the class lists of the model (catalogue), so absent classes give zero columns.
"""
import numpy as np
from itertools import combinations, combinations_with_replacement, product
from collections import defaultdict

SHAPE = (10, 10, 11)


def pair_degree(counts, colours, edges, i):
    return tuple(n[i] + n[2] + len(edges) * int(a == colours[1 - i]) for a, n in enumerate(counts) if a != colours[i])


class Direct:
    def __init__(self, w, views, drop=True):
        self.w = w
        self.shape = shape = tuple(w.sizes)
        # size-preserving relabellings: label context x -> physical context s[x]
        from itertools import permutations
        self.aut = [s for s in permutations(range(3)) if tuple(w.sizes[k] for k in s) == w.sizes]
        if views is None:   # observed degrees (real examples of other sizes)
            self.degs = {o: sorted({(w.deg(i, w.ctx[q[1]]), w.deg(i, w.ctx[q[2]])) for q in qs for i in w.ctx[q[0]]})
                         for o, qs in w.orders.items()}
        else:
            self.degs = {o: sorted({pair_degree(c, col, e, 0) for c, col, e, *_ in v}) for o, v in views.items()}
        # full classes (label context, degrees towards the other labels in increasing order)
        self.classes = []
        for x in range(3):
            oth = [k for k in range(3) if k != x]
            o = (self.shape[x], self.shape[oth[0]], self.shape[oth[1]])
            self.classes += [(x, d) for d in self.degs[o]]
        self.classes.sort()
        self.last = {x: max(u for u in self.classes if u[0] == x) if drop else None for x in range(3)}
        self.keep = [u for u in self.classes if u != self.last[u[0]]]
        self.t = 10 * w.p

    # physical members of a class for relabelling s
    def members(self, s, u):
        x, d = u
        c = [self.w.ctx[k] for k in s]
        oth = [k for k in range(3) if k != x]
        return [i for i in c[x] if (self.w.deg(i, c[oth[0]]), self.w.deg(i, c[oth[1]])) == d]

    def setup(self, s):
        c = [self.w.ctx[k] for k in s]
        mem = {u: self.members(s, u) for u in self.classes}
        assert sum(map(len, mem.values())) == self.w.n, "class outside the catalogue"
        D = {}
        for u in self.classes:
            for x in range(3):
                if u[0] == x:
                    D[u, x] = np.array([int(j in mem[u]) for j in c[x]])
                else:
                    D[u, x] = np.array([int(self.w.adj[j, mem[u]].sum()) if mem[u] else 0 for j in c[x]])
        L = {}
        for u in self.classes:
            for x in range(3):
                if u[0] == x:
                    L[u, x] = np.array([self.t[j] if j in mem[u] else 0.0 for j in c[x]])
                else:
                    L[u, x] = np.array([self.t[mem[u]][self.w.adj[j, mem[u]]].sum() if mem[u] else 0.0 for j in c[x]])
        return c, mem, D, L

    def gram(self, vecs, real=True):
        M = np.array(vecs).T
        g = M.conj().T @ self.w.G @ M
        return g.real

    def average(self, fn):
        return sum(fn(s) for s in self.aut) / len(self.aut)

    # ---- joint_neighbors ----
    def V(self, c, D, u, x):
        v = np.zeros(self.w.n + 1, complex)
        v[c[x]] = D[u, x]
        return v

    def neighbors_vector(self):
        cols = [None] + [(u, x) for u in self.keep for x in range(3)]

        def fn(s):
            c, mem, D, L = self.setup(s)
            vec = [np.sqrt(10) * (self.w.e(self.w.n) if k is None else self.V(c, D, *k)) for k in cols]
            return self.gram(vec)

        return self.average(fn)

    def neighbors_scalar(self, x):
        keep = sorted((u, k) for u in self.classes for k in (0, 1) if k or u[0] == x or u != self.last[u[0]])

        def fn(s):
            c, mem, D, L = self.setup(s)
            H = np.array([(D, L)[k][u, x] for u, k in keep], float)
            return H @ H.T

        return self.average(fn)

    def weights(self, x):
        out = [(10, -9)]
        if self.shape[x] == 10 and self.shape.count(10) >= 2:
            out.append((-2413, 12000))
        return out

    def weighted(self, x, al, be):
        """Block and the list of nonnegative rows of joint_neighbors.weighted, in code order."""
        keep = [u for u in self.classes if u[0] == x or u != self.last[u[0]]]
        idx = [self.classes.index(u) for u in keep]

        def full(s):
            c, mem, D, L = self.setup(s)
            H = np.array([D[u, x] for u in self.classes], float)
            wt = al + be * self.t[c[x]]
            return (H * wt) @ H.T

        def sq(s):
            c, mem, D, L = self.setup(s)
            wt = al + be * self.t[c[x]]
            return np.array([(wt * D[u, x] * (D[u, x] - 1)).sum() for u in self.classes])

        W, Q = self.average(full), self.average(sq)
        pos = []
        for a, u in enumerate(self.classes):
            pos += [W[a, b] for b, v in enumerate(self.classes) if u <= v]
            if u[0] != x:
                pos.append(Q[a])
        return W[np.ix_(idx, idx)], np.array(pos)

    # ---- joint_neighbor_projection (quotient, full) ----
    def projection_targets(self):
        used = set()
        for n in (1, 2):
            for tg in combinations(range(3), n):
                k = tuple(sorted(self.shape[x] for x in tg))
                if k not in used:
                    used.add(k)
                    yield tg

    def projection(self, tg):
        nb = [(u, y) for u in self.keep if u[0] not in tg for y in range(3) if y != u[0]]
        pr = [(u, x) for u in self.keep for x in tg if x != u[0]]

        def fn(s):
            c, mem, D, L = self.setup(s)
            F = {u: self.w.sumf(mem[u]) if mem[u] else np.zeros(self.w.n + 1, complex) for u in self.keep}
            vec = [self.w.e(self.w.n)] + [F[u] for u in self.keep]
            vec += [self.V(c, D, u, y) for u, y in nb]
            vec += [self.w.proj(c[x], F[u]) for u, x in pr]
            return 100 * self.gram(vec)

        return self.average(fn)

    # ---- joint_neighbor_center (full) ----
    def center(self, x):
        cols = [(u, k) for u in self.classes for k in (0, 1) if u != self.last[u[0]] or k]

        def fn(s):
            c, mem, D, L = self.setup(s)
            H = np.array([(D, L)[k][u, x] for u, k in cols], float)
            out = np.zeros((len(cols),) * 2)
            for a, b in combinations(range(H.shape[1]), 2):
                v = H[:, a] - H[:, b]
                out += np.outer(v, v)
            return out

        return self.average(fn)

    # ---- joint_neighbor_frame ----
    def frame_weighted(self, x, al, be):
        rows = [u for u in self.classes if u[0] == x or u in self.keep]

        def fn(s):
            c, mem, D, L = self.setup(s)
            H = [D[u, x].astype(float) for u in rows] + [np.full(len(c[x]), float(len(mem[u]))) for u in self.keep]
            H = np.array(H)
            return (H * (al + be * self.t[c[x]])) @ H.T

        return self.average(fn)

    def frame(self, H):
        """Sum of the three positive parts: frame form, weighted differences, lifted state products."""
        r = [round(90 / a) for a in self.shape]
        cols = [(u, x) for x in range(3) for u in self.keep]
        extra = [(v, z) for z in range(2) for v in [None] + self.keep]
        U = 20 * (3 * np.eye(3) - np.ones((3, 3)))
        parts = {}

        def fn(s):
            c, mem, D, L = self.setup(s)
            n = {u: len(mem[u]) for u in self.keep}
            n[None] = 1
            t = self.t
            W, b, vec = [], [], []
            for u, x in cols:
                Y = 10 * self.V(c, D, u, x)
                q = D[u, x].sum()
                m = (t[c[x]] * D[u, x]).sum()
                w = 9 * Y - r[x] * q * self.w.e(self.w.n)
                bb = 9 * m - r[x] * q
                W.append(w)
                b.append(bb)
                vec.append(w - bb * self.w.e(self.w.n))
            b = np.array(b)
            g = self.gram(vec)
            tgt = np.array([x for u, x in cols])
            same = (tgt[:, None] == tgt[None, :]).astype(float)
            P1 = (H * same - 20) * g
            P2 = np.zeros_like(g)
            for x in range(3):
                de = 10 - 9 * t[c[x]]
                M = np.array([D[u, y] if y == x else np.zeros(len(c[x])) for u, y in cols], float)
                for a, bq in combinations(range(len(c[x])), 2):
                    v = M[:, a] - M[:, bq]
                    P2 += de[a] * de[bq] * np.outer(v, v)
            P2 *= 60 - H
            # vectors b_i u_X and 10 n_V u_Z with Gram U of the u
            coef = np.concatenate([b, [10 * n[v] for v, z in extra]])
            lab = np.concatenate([tgt, [z for v, z in extra]]).astype(int)
            P3 = np.outer(coef, coef) * U[np.ix_(lab, lab)]
            k = len(cols)
            out = P3.copy()
            out[:k, :k] += P1 + P2
            parts[s] = (P1, P2, P3)
            return out

        res = self.average(fn)
        self.frame_parts = parts
        return res

    # ---- joint_neighbor_root ----
    def state_counts(self):
        rows = [(u, x) for x in range(3) for u in self.keep]
        cols = [None] + self.keep

        def fn(s):
            c, mem, D, L = self.setup(s)
            vec = [10 * self.V(c, D, u, x) for u, x in rows]
            vec += [10 * (1 if v is None else len(mem[v])) * self.w.e(self.w.n) for v in cols]
            return self.gram(vec)

        return self.average(fn)

    def rooted(self, x):
        main = [(u, k) for u in self.classes if u[0] == x for k in range(4)]
        oth = [k for k in range(3) if k != x]
        other = [v for v in self.keep if v[0] != x]

        def fn(s):
            c, mem, D, L = self.setup(s)
            w = self.w
            M = [np.array([self.t[c[y]][w.adj[i, c[y]]].sum() for i in c[x]]) for y in oth]
            marks = [np.ones(len(c[x])), self.t[c[x]], *M]
            H = [D[u, x] * marks[k] for u, k in main]
            H += [np.full(len(c[x]), float(len(mem[v]))) for v in self.keep]
            H += [D[v, x].astype(float) for v in other]
            H = np.array(H)
            return H @ H.T

        return self.average(fn)

    # ---- triples for the rectangles ----
    def rectangle_columns(self, o, cross, basis):
        """All triples i in A, z in B, w in Y distinct neighbours of i, per physical order."""
        w = self.w
        t = self.t
        degs = self.degs[o]
        labels = [(other, mask) for other in range(2 - cross) for mask in (1, 2, 3)]
        out = []
        for q in w.orders[o]:
            A, B, C = (w.ctx[k] for k in q)
            Y = C if cross else B
            for i in A:
                d = (w.deg(i, B), w.deg(i, C))
                for z in B[w.adj[i, B]]:
                    for y in Y[w.adj[i, Y]]:
                        if y == z:
                            continue
                        m = []
                        for other, mask in labels:
                            J = [j for j in (C if other else A) if j != i and int(w.adj[j, z]) + 2 * int(w.adj[j, y]) == mask]
                            m.append(len(J))
                        if basis == 1:
                            u = [1.0]
                        else:
                            u = [1.0, t[i], t[z], t[y], 10 * w.G[z, i], 10 * w.G[y, i]]
                        v = np.zeros(len(degs) * len(u) + len(m), complex)
                        k = degs.index(d) * len(u)
                        v[k:k + len(u)] = u
                        v[len(degs) * len(u):] = m
                        out.append((v, t[i], t[z], t[y]))
        return out, len(w.orders[o])

    def rectangles(self, o, cross, which):
        key = ("rc", o, cross)
        if key not in self.w.cache:
            self.w.cache[key] = self.rectangle_columns(o, cross, 1)
        rows, num = self.w.cache[key]
        k = {"i": 1, "z": 2, "w": 3}
        M = 0
        for r in rows:
            q = 1 if which == "count" else 10 - 9 * r[k[which]]
            M = M + q * np.outer(r[0], r[0].conj()).real
        return M / num

    def rectangle_cov(self, o, cross):
        rows, num = self.rectangle_columns(o, cross, 6)
        V = np.array([r[0] for r in rows])
        M = (V.T @ V.conj()).real / num
        nd = len(self.degs[o]) * 6
        size = M.shape[0]
        if cross:
            return [M]
        even, odd = [], []

        def unit(j, k=None, s=1):
            v = np.zeros(size)
            v[j] = 1
            if k is not None:
                v[k] = s
            return v

        for j in range(0, nd, 6):
            even += [unit(j), unit(j + 1)]
            for h in (j + 2, j + 4):
                even.append(unit(h, h + 1))
                odd.append(unit(h, h + 1, -1))
        for j in range(nd, size, 3):
            even.append(unit(j, j + 1))
            odd.append(unit(j, j + 1, -1))
            even.append(unit(j + 2))
        return [np.array(b) @ M @ np.array(b).T for b in (even, odd)]

    # ---- terminal counts ----
    def terminal(self, o):
        """Sum over ordered pairs z != w in B of (10-9t_z) v v^T."""
        w = self.w
        a, b, c = o
        # labels: (side, degrees towards B first, kind) and (2, degrees of z to (A,C), "z")
        labs = [(0, d, k) for d in self.degs[o] for k in ("both", "w")]
        labs += [(1, d, k) for d in self.degs[c, b, a] for k in ("both", "w")]
        labs += [(2, d, "z") for d in self.degs[b, a, c]]
        labs.sort()
        M = np.zeros((len(labs),) * 2)
        for q in w.orders[o]:
            A, B, C = (w.ctx[k] for k in q)
            for z in B:
                dz = (w.deg(z, A), w.deg(z, C))
                for y in B:
                    if y == z:
                        continue
                    v = np.zeros(len(labs))
                    for side, S, T in ((0, A, C), (1, C, A)):
                        for i in S[w.adj[y, S]]:
                            d = (w.deg(i, B), w.deg(i, T))
                            v[labs.index((side, d, "w"))] += 1
                            if w.adj[i, z]:
                                v[labs.index((side, d, "both"))] += 1
                    v[labs.index((2, dz, "z"))] = 1
                    M += (10 - 9 * self.t[z]) * np.outer(v, v)
        return M / len(w.orders[o]), labs

    # ---- terminal projection ----
    def phi(self, i, B, Y):
        w = self.w
        return [w.e(w.n), w.e(i), w.sumf(B[w.adj[i, B]]), w.sumf(Y[w.adj[i, Y]]), w.proj(B, w.e(i))]

    def terminal_projection(self, o, mode):
        w = self.w
        a, b, c = o
        lab = lambda side, d: (side,) + d[: {"context": 0, "degree": 1, "full": 2}[mode]]
        groups = sorted({lab(0, d) for d in self.degs[o]} | {lab(1, d) for d in self.degs[c, b, a]})
        tot = 0
        for q in w.orders[o]:
            A, B, C = (w.ctx[k] for k in q)
            V = {(z, H): [np.zeros(w.n + 1, complex) for _ in range(5)] for z in B for H in groups}
            for side, S, T in ((0, A, C), (1, C, A)):
                for i in S:
                    H = lab(side, (w.deg(i, B), w.deg(i, T)))
                    P = self.phi(i, B, T)
                    for z in B[w.adj[i, B]]:
                        for k, u in enumerate(P):
                            V[z, H][k] = V[z, H][k] + u - w.proj([z], u)
            lists = [np.array([v for H in groups for v in V[z, H]]).T for z in B]
            M = 0
            for x, y in combinations(range(b), 2):
                E = lists[x] - lists[y]
                M = M + (E.conj().T @ w.G @ E).real
            tot = tot + 10 * M
        return tot / len(w.orders[o]), groups

    # ---- harmonic ----
    @staticmethod
    def matchings(ground, j):
        """unordered sets of j disjoint pairs, each oriented increasingly."""
        ground = list(ground)
        if j == 0:
            yield ()
            return
        pairs = list(combinations(ground, 2))
        for combo in combinations(pairs, j):
            used = [x for pr in combo for x in pr]
            if len(set(used)) == 2 * j:
                yield combo

    def labels_vector(self, ground, S, j):
        S = set(S)
        key = ("mt", tuple(ground), j)
        if key not in self.w.cache:
            self.w.cache[key] = list(self.matchings(ground, j))
        return np.array([np.prod([int(u in S) - int(v in S) for u, v in m]) if m else 1 for m in self.w.cache[key]], float)

    def harmonic(self, o, levels=(1, 2), mixed=((1, 1),), mode="degree"):
        w, t = self.w, self.t
        a, b, c = o
        lab = lambda side, d: (side,) + d[: {"context": 0, "degree": 1, "full": 2}[mode]]
        groups = sorted({lab(0, d) for d in self.degs[o]} | {lab(1, d) for d in self.degs[c, b, a]})
        res = defaultdict(lambda: 0)
        for q in w.orders[o]:
            A, B, C = (w.ctx[k] for k in q)
            data = []
            for side, S, T in ((0, A, C), (1, C, A)):
                for i in S:
                    Si, Ti = set(B[w.adj[i, B]].tolist()), set(T[w.adj[i, T]].tolist())
                    data.append((lab(side, (len(Si), len(Ti))), side, i, Si, Ti, T, self.phi(i, B, T)))
            half = lambda M: np.linalg.cholesky(M) if False else None

            def add(key, items, ncol, groups=groups):
                """items: (group, label vector, list of coefficient columns or scalars)."""
                size = len(groups) * ncol
                M = np.zeros((size, size))
                # sum over i in U of v(i) (x) Phi_i, as arrays [label, coefficient] per column
                acc = {}
                for g, lv, cols in items:
                    for k, u in enumerate(cols):
                        key2 = groups.index(g) * ncol + k
                        acc[key2] = acc.get(key2, 0) + np.multiply.outer(lv, u)
                for x, u in acc.items():
                    for y, v in acc.items():
                        if y < x:
                            continue
                        if np.ndim(u) == 2:
                            val = np.einsum("lm,mn,ln->", u.conj(), w.G, v, optimize=True).real
                        else:
                            val = (u * v).sum()
                        M[x, y] = M[y, x] = val
                res[key] = res[key] + 10 * M

            for j in levels:
                items = [(g, self.labels_vector(B, Si, j), P) for g, side, i, Si, Ti, T, P in data]
                add(("vector", j, 0, None), items, 5)
                items = [(g, self.labels_vector(B, Si, j), [1.0, t[i]]) for g, side, i, Si, Ti, T, P in data]
                add(("mass", j, 0, None), items, 2)
                for z in B:
                    rest = [x for x in B if x != z]
                    items, items2 = [], []
                    for g, side, i, Si, Ti, T, P in data:
                        if z in Si:
                            lv = self.labels_vector(rest, Si - {z}, j)
                            items.append((g, lv, [w.proj([z], P[0]), w.proj([z], P[1])]))
                            items2.append((g, lv, [u - w.proj([z], u) for u in P]))
                    add(("endpoint", j, 0, None), items, 2)
                    add(("residual", j, 0, None), items2, 5)
            for j, l in mixed:
                for sd in (0, 1):
                    gr = [g for g in groups if g[0] == sd]
                    it1, it2 = [], []
                    for g, side, i, Si, Ti, T, P in data:
                        if side == sd:
                            lv = np.multiply.outer(self.labels_vector(B, Si, j), self.labels_vector(T, Ti, l)).ravel()
                            it1.append((g, lv, P))
                            it2.append((g, lv, [1.0, t[i]]))
                    add(("vector", j, l, sd), it1, 5, gr)
                    add(("mass", j, l, sd), it2, 2, gr)
        return {k: v / len(w.orders[o]) for k, v in res.items()}

    # ---- tensor ----
    def tensor(self, H, mode="four"):
        """Class sums of 100 Re K conj(L) for the listed pairs of kernels, in the code's order."""
        w = self.w
        n = w.n
        lab = {"four": lambda d: tuple(int(k >= 4) for k in d), "full": lambda d: d,
               "side": lambda d: tuple(max(2, min(k, 4)) for k in d)}[mode]
        classes = sorted({(x, lab(d)) for x, d in self.classes})
        rp = np.sqrt(w.p)
        g = lambda M: M[:n, :n] / rp[:, None] / rp[None, :]     # entries between unit events g_i
        J = np.outer(rp, rp)
        I = g(w.G)
        P = [g(X) for X in w.PX]
        S2 = g(w.SS)
        res = {}
        first = {k: self.shape.index(k) for k in self.shape}
        for s in self.aut:
            c = [w.ctx[k] for k in s]
            home = np.zeros(n, int)
            for x in range(3):
                home[c[x]] = x
            same = (home[:, None] == home[None, :]).astype(float)
            ker = {}
            for x in range(3):
                ker["P", x] = P[s[x]] - J
                ker["Q", x] = I - P[s[x]]
            ker["F", 0] = H * (I - J) - 20 * (sum(P) - 3 * J)
            ker["T", 0] = (H * same - 20) * (I - J)
            ker["J", 0] = J
            for x in range(3):
                if first[self.shape[x]] == x:
                    blk = np.outer(home == x, home == x)
                    ker["M", x] = np.where(blk, S2, 0)
                    ker["N", x] = np.where(blk, (self.shape[x] - 9) * (I - J) - S2, 0)
            ind = {u: np.zeros(n) for u in classes}
            for i in range(n):
                x = home[i]
                oth = [k for k in range(3) if k != x]
                ind[x, lab((w.deg(i, c[oth[0]]), w.deg(i, c[oth[1]])))][i] = 1
            for a in ker:
                for b in ker:
                    cols = [u for u in classes if all(not (nm in "MN" and u[0] != k) and not (nm == "Q" and u[0] == k) for nm, k in (a, b))]
                    if not cols:
                        continue
                    K = 100 * (ker[a] * ker[b].conj()).real
                    X = np.array([ind[u] for u in cols])
                    res[a, b] = res.get((a, b), 0) + X @ K @ X.T / len(self.aut)
        return res, classes, ker
