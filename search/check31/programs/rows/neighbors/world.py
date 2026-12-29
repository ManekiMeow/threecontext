"""Own evaluation of the model coordinates from their definitions.

A World is a labelled 3-context configuration: event Gram matrix G (index n = state),
context lists and an adjacency relation E (superset of the nonzero overlaps).
Vectors are coefficient columns over the n+1 generators, the form is G.
"""
import sys
from itertools import permutations
from collections import defaultdict
import numpy as np


class World:
    def __init__(self, ctx, adj, G):
        self.ctx = [np.array(sorted(c)) for c in ctx]
        self.sizes = tuple(len(c) for c in ctx)
        self.n = sum(self.sizes)
        self.adj = np.array(adj, dtype=bool)
        self.G = np.array(G, dtype=complex)
        self.p = np.real(np.diag(self.G))[: self.n].copy()
        assert abs(self.G[self.n, self.n] - 1) < 1e-12
        self.home = np.zeros(self.n, int)
        for x, c in enumerate(self.ctx):
            self.home[c] = x
        self.orders = defaultdict(list)
        for q in permutations(range(3)):
            self.orders[tuple(self.sizes[i] for i in q)].append(q)
        # <f_i, P_X f_j> for the full context projections, all i,j
        self.PX, self.Pcoef = [], []
        for c in self.ctx:
            C = np.zeros((self.n + 1, self.n + 1), complex)
            C[c, :] = self.G[c, :] / self.p[c][:, None]
            self.Pcoef.append(C)               # coefficient columns of P_X e_j
            self.PX.append(self.G @ C)          # <e_i, P_X e_j>
        S = 2 * sum(self.Pcoef) - 3 * np.eye(self.n + 1)
        S[self.n, :] -= 3 * self.G[self.n, :]
        self.Scoef = S
        self.SS = S.conj().T @ self.G @ S       # <S e_i, S e_j>
        self.cache = {}

    # ---------- basic consistency of the data ----------
    def check(self, tol=1e-9):
        n, G = self.n, self.G
        assert np.abs(G - G.conj().T).max() < tol
        for x, c in enumerate(self.ctx):
            assert abs(self.p[c].sum() - 1) < tol
            sub = G[np.ix_(c, c)] - np.diag(self.p[c])
            assert np.abs(sub).max() < tol
            assert np.abs(G[c, :].sum(0) - G[n, :]).max() < tol, np.abs(G[c, :].sum(0) - G[n, :]).max()
        assert np.abs(G[n, :n] - self.p).max() < tol
        off = np.abs(G[:n, :n]) > tol
        np.fill_diagonal(off, False)
        assert not (off & ~self.adj).any()
        A = self.adj.astype(int)
        assert ((A @ A) * A).sum() == 0, "triangle"
        assert (self.adj == self.adj.T).all()
        for c in self.ctx:
            assert not self.adj[np.ix_(c, c)].any()

    def deg(self, i, c):
        return int(self.adj[i, c].sum())

    def sumf(self, S):
        v = np.zeros(self.n + 1, complex)
        v[list(S)] = 1
        return v

    def e(self, i):
        v = np.zeros(self.n + 1, complex)
        v[i] = 1
        return v

    def proj(self, S, v):
        """Projection of a coefficient vector on the span of the f_k, k in S (one context)."""
        out = np.zeros(self.n + 1, complex)
        S = np.array(list(S), int)
        if len(S):
            out[S] = (self.G[S, :] @ v) / self.p[S]
        return out

    def ip(self, u, v):
        return np.vdot(u, self.G @ v)

    # ---------- pair tables ----------
    def pair_data(self, o):
        """profile -> list of (A,B,C physical index lists, i, j, cells)."""
        if ("pd", o) in self.cache:
            return self.cache["pd", o]
        out = defaultdict(list)
        for q in self.orders[o]:
            phys = [self.ctx[k] for k in q]
            A, B, C = phys
            for i in A:
                for dest, pool in ((0, A), (1, B)):
                    for j in pool:
                        if i == j:
                            continue
                        counts, cells = [], {}
                        for x, c in enumerate(phys):
                            row = []
                            for mask in (1, 2, 3):
                                ks = [k for k in c if k != i and k != j and int(self.adj[i, k]) + 2 * int(self.adj[j, k]) == mask]
                                row.append(len(ks))
                                if ks:
                                    cells[x, mask] = ks
                            counts.append(tuple(row))
                        edge = ((0, 1),) if self.adj[i, j] else ()
                        out[(0, dest), edge, tuple(counts)].append((q, i, j, cells))
        self.cache["pd", o] = out
        return out

    def pair_gram(self, o, key):
        """Average of 10 Re Gram of psi,f_i,f_j,cell sums,cell projections, with indicator."""
        if ("pg", o, key) in self.cache:
            return self.cache["pg", o, key]
        (c, edges, counts) = key
        facts = self.pair_data(o).get(key, [])
        a, b, _ = o
        samples = len(self.orders[o]) * a * (b if c[1] else a - 1)
        labels = [(x, m) for x in range(3) for m in (1, 2, 3) if counts[x][m - 1]]
        pr = [(r, x, m) for x, m in labels if x not in c for r in (0, 1) if m >> r & 1]
        size = 3 + len(labels) + len(pr)
        total = np.zeros((size, size))
        for q, i, j, cells in facts:
            cols = [self.e(self.n), self.e(i), self.e(j)] + [self.sumf(cells[l]) for l in labels]
            cols += [self.proj(cells[x, m], self.e((i, j)[r])) for r, x, m in pr]
            M = np.array(cols).T
            total += 10 * np.real(M.conj().T @ self.G @ M)
        out = len(facts) / samples, total / samples, labels, {u: 3 + len(labels) + k for k, u in enumerate(pr)}
        self.cache["pg", o, key] = out
        return out

    def pair_scalar(self, o, dest, edge, counts, fn):
        key = (0, dest), ((0, 1),) if edge else (), counts
        a, b, _ = o
        samples = len(self.orders[o]) * a * (b if dest else a - 1)
        return sum(fn(q, i, j) for q, i, j, _ in self.pair_data(o).get(key, [])) / samples

    def roots(self, o, d):
        for q in self.orders[o]:
            A, B, C = (self.ctx[k] for k in q)
            for i in A:
                if (self.deg(i, B), self.deg(i, C)) == d:
                    yield q, i

    def root_scalar(self, o, d, fn):
        return sum(fn(q, i) for q, i in self.roots(o, d)) / (len(self.orders[o]) * o[0])

    # ---------- coordinates by name ----------
    def value(self, name):
        if name in self.cache:
            return self.cache[name]
        v = self._value(name)
        self.cache[name] = v
        return v

    def _value(self, name):
        p, G, n = self.p, self.G, self.n
        t = 10 * p
        if name[0] == "moment":
            if name[1] == ():
                return 1.0
            raise KeyError(name)
        if isinstance(name[0], tuple):
            o = name[0]
            if name[1] == "energy":
                counts = name[2]
                return self.pair_scalar(o, 1, True, counts, lambda q, i, j: 10 * abs(G[i, j]) ** 2 / p[j])
            if name[1] == "twice":
                raise KeyError(name)
            key = name[1]
            r, g, labels, pr = self.pair_gram(o, key)
            tag = name[2:]
            if tag == ("r",):
                return r
            if tag == (0,):
                return g[1, 1]
            if tag == (1,):
                return g[2, 2]
            if tag == ("x",):
                return g[1, 2]
            if tag[0] == "norm":
                _, i, j = tag
                k = pr[(i, *labels[j - 3])]
                return g[k, k]
            if tag[0] == "cross":
                return g[pr[0, tag[1], 3], pr[1, tag[1], 3]]
            if tag[0] == "entry":
                return g[tag[1], tag[2]]
            assert len(tag) == 2 and all(isinstance(z, int) for z in tag), name
            return g[tag[0], tag[1]]
        if name[0] == "joint":
            if name[1] == "half_second":
                o, d = name[2]
                return self.root_scalar(o, d, lambda q, i: t[i] ** 2) / 2
            o, dest, edge, counts = name[2]
            assert edge
            if name[1] == "square":
                return self.pair_scalar(o, dest, edge, counts, lambda q, i, j: abs(G[i, j]) ** 2 / (p[i] * p[j]))
            if name[1] == "half_product":
                return self.pair_scalar(o, dest, edge, counts, lambda q, i, j: t[i] * t[j]) / 2
            raise KeyError(name)
        if name[0] == "spectral" and name[1] == "pair":
            _, _, kind, dest, o, counts, side = name
            PX, SS = self.PX, self.SS

            def H(q, i, j, s):
                # projection of the partner on the s-th unused local context
                return PX[q[2]][i, j] if (dest or s) else PX[q[1]][i, j]

            fn = {
                "product": lambda q, i, j: t[i] * t[j] / 2,
                "norm": lambda q, i, j: abs(H(q, i, j, side)) ** 2 / (p[i] * p[j]),
                "mix": lambda q, i, j: (H(q, i, j, 0) * np.conj(H(q, i, j, 1))).real / (p[i] * p[j]),
                "path_mix": lambda q, i, j: (H(q, i, j, side) * np.conj(SS[i, j])).real / (p[i] * p[j]),
                "path_norm": lambda q, i, j: abs(SS[i, j]) ** 2 / (p[i] * p[j]),
            }[kind]
            return self.pair_scalar(o, dest, False, counts, fn)
        if name[0] == "spectral" and name[1] == "root":
            _, _, kind, o, d = name
            scale = {"r": 1, "t": 2, "q": 1, "w": 2, "m": 16, "y": 16, "diag": 1, "diag_mix": 1,
                     "mass2": 128, "mass_mix": 128, "qm": 16, "qm_other": 16}[kind]

            def fn(q, i):
                B, C = self.ctx[q[1]], self.ctx[q[2]]
                qb, qc = PXd(1), PXd(2)
                mb = 10 * p[B][self.adj[i, B]].sum()
                mc = 10 * p[C][self.adj[i, C]].sum()
                return {"r": 1, "t": t[i], "q": qb, "w": t[i] * qb, "m": mb, "y": t[i] * mb, "diag": qb * qb,
                        "diag_mix": qb * qc, "mass2": mb * mb, "mass_mix": mb * mc, "qm": qb * mb, "qm_other": qb * mc}[kind]

            total = 0
            for q, i in self.roots(o, d):
                def PXd(k, q=q, i=i):
                    return self.PX[q[k]][i, i].real / p[i]
                total += fn(q, i)
            return total / (len(self.orders[o]) * o[0]) / scale
        if name[0] == "wedge_second":
            _, o, d, h = name
            a, b, _ = o
            total = 0
            for q in self.orders[o]:
                A, B, C = (self.ctx[k] for k in q)
                for i in A:
                    if (self.deg(i, B), self.deg(i, C)) != d:
                        continue
                    for j in B:
                        if self.adj[i, j] and (self.deg(j, A), self.deg(j, C)) == h:
                            total += t[i] ** 2
            return total / (len(self.orders[o]) * a * b)
        if name[0] == "path_edge":
            o, dest, edge, counts = name[1]
            return self.pair_scalar(o, dest, edge, counts, lambda q, i, j: 100 * abs(G[i, j]) ** 2)
        if name[0] == "rect_mix":
            _, o, d = name

            def fn(q, i):
                B = self.ctx[q[1]]
                zs = B[self.adj[i, B]]
                return (t[zs] * 10 * G[i, zs].real).sum()

            return self.root_scalar(o, d, fn)
        if name[0] == "rect":
            _, scheme, which, o, cross, counts, k = name
            assert scheme == ((4,), False)
            a, b, c = o
            v = (b, c, a) if cross else (b, a, c)
            side = 2 if cross else 1
            data = self.pair_data(v)
            tot = 0
            for (cc, edges, cn), facts in data.items():
                if cc != (0, cross) or cn != counts or edges:
                    continue
                for q, z, w, cells in facts:
                    # local contexts of the view -> A,B,C of o
                    if cross:
                        B, C, A = (self.ctx[u] for u in q)
                    else:
                        B, A, C = (self.ctx[u] for u in q)
                    for i in cells.get((side, 3), []):
                        d = self.deg(i, C if cross else B)
                        if int(d >= 4) == k:
                            tot += {"z": 10 - 9 * t[z], "i": 10 - 9 * t[i], "count": 1}[which]
            samples = len(self.orders[v]) * b * (c if cross else b - 1)
            return tot / samples / a
        if name[0] == "quotient":
            _, mode, o, d, h, k = name
            assert mode == "full"
            tot = 0
            for q in self.orders[o]:
                A, B, C = (self.ctx[u] for u in q)
                U = [i for i in A if (self.deg(i, B), self.deg(i, C)) == d]
                V = [j for j in B if (self.deg(j, A), self.deg(j, C)) == h]
                W = [self.sumf(U) - p[U].sum() * self.e(n), self.sumf(V) - p[V].sum() * self.e(n)]
                PA, PB, PC = (self.Pcoef[u] for u in q)
                L, M = ((PB, PA), (PC, PA), (PB, PC))[k]
                tot += 100 * self.ip(L @ W[0], M @ W[1]).real
            return tot / len(self.orders[o]) / 25
        raise KeyError(name)


# ---------- formal data ----------
def masses(rng, k, lo, hi):
    """Random probabilities in [lo, hi] summing to one."""
    while True:
        x = lo + (hi - lo) * rng.random(k)
        for _ in range(200):
            x += (1 - x.sum()) / k
            x = np.clip(x, lo, hi)
        if abs(x.sum() - 1) < 1e-13:
            return x


def formal(adj, sizes, rng, zero=0.1, lo=0.0202, hi=1 / 9, real=False, sharp=False):
    """Random Hermitian data on a graph: zero on nonedges, orthogonal contexts, state sums."""
    n = sum(sizes)
    ctx = np.split(np.arange(n), np.cumsum(sizes)[:-1])
    p = np.concatenate([masses(rng, k, lo, hi) for k in sizes])
    G = np.zeros((n + 1, n + 1), complex)
    G[np.arange(n), np.arange(n)] = p
    G[n, n] = 1
    G[n, :n] = G[:n, n] = p
    for x in range(3):
        for y in range(x + 1, 3):
            A, B = ctx[x], ctx[y]
            while True:
                mask = adj[np.ix_(A, B)] & (rng.random((len(A), len(B))) >= zero)
                ii, jj = np.nonzero(mask)
                m = len(ii)
                L = np.zeros((len(A) + len(B), m))
                L[ii, np.arange(m)] = 1
                L[len(A) + jj, np.arange(m)] = 1
                rhs = np.concatenate([p[A], p[B]]).astype(complex)
                z = 0.03 * (rng.standard_normal(m) + (0 if real else 1j) * rng.standard_normal(m)) + 0.03
                z = z + np.linalg.lstsq(L.astype(complex), rhs - L @ z, rcond=None)[0]
                if np.abs(L @ z - rhs).max() < 1e-12:
                    break
            M = np.zeros((len(A), len(B)), complex)
            M[ii, jj] = z
            G[np.ix_(A, B)] = M
            G[np.ix_(B, A)] = M.conj().T
    return World(ctx, adj, G)


def load_graphs(path="graphs.txt"):
    out = {}
    for line in open(path):
        q = line.split()
        N = [int(x) for x in q[2:]]
        adj = np.array([[bool(N[i] >> j & 1) for j in range(31)] for i in range(31)])
        out[q[0], int(q[1])] = adj
    return out
