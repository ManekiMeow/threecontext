"""Formal and positive configurations: contexts, graph and Gram matrix of the weighted vectors f_i.

Formal data satisfy exactly the linear facts: f's of one context orthogonal, <f_i,f_j> = 0 for nonedges,
the f's of each context have the same inner products with everything (they sum to the same state).
They are NOT positive semidefinite in general.
"""
import itertools
import random

import numpy as np


class Config:
    def __init__(self, ctx, edges, X, name=""):
        self.ctx = [list(c) for c in ctx]
        self.n = sum(map(len, ctx))
        self.X = np.asarray(X, complex)
        self.p = self.X.diagonal().real.copy()
        self.E = np.zeros((self.n, self.n), bool)
        for i, j in edges:
            self.E[i, j] = self.E[j, i] = True
        self.name = name
        self.check()

    def check(self):
        X, E, p = self.X, self.E, self.p
        assert np.allclose(X, X.conj().T, atol=1e-13)
        where = np.zeros(self.n, int)
        for k, c in enumerate(self.ctx):
            where[c] = k
        self.where = where
        for i in range(self.n):
            for j in range(self.n):
                if i != j and not E[i, j]:
                    assert abs(X[i, j]) < 1e-14
                if E[i, j]:
                    assert where[i] != where[j]
        for c in self.ctx:
            assert np.allclose(X[c].sum(0), p, atol=1e-12), "state equation"
            assert abs(p[c].sum() - 1) < 1e-12
        A = E.astype(int)
        assert np.trace(A @ A @ A) == 0, "triangle"

    def sizes(self):
        return tuple(map(len, self.ctx))

    def orders(self):
        for perm in itertools.permutations(range(3)):
            yield tuple(self.ctx[k] for k in perm)


def consistent(ctx, edges, p, fixed=()):
    """Closest masses for which every component of every two-context graph has the same mass on both sides."""
    n = len(p)
    rows, rhs = [], []
    for c in ctx:
        v = np.zeros(n)
        v[c] = 1
        rows.append(v)
        rhs.append(1.0)
    for i in fixed:
        v = np.zeros(n)
        v[i] = 1
        rows.append(v)
        rhs.append(p[i])
    for a, b in itertools.combinations(range(3), 2):
        comp = {i: i for i in ctx[a] + ctx[b]}

        def find(i):
            while comp[i] != i:
                i = comp[i]
            return i

        for i, j in edges:
            if i in comp and j in comp:
                comp[find(i)] = find(j)
        for r in {find(i) for i in comp}:
            v = np.zeros(n)
            for i in comp:
                if find(i) == r:
                    v[i] = 1 if i in ctx[a] else -1
            rows.append(v)
            rhs.append(0.0)
    R, h = np.array(rows), np.array(rhs)
    q = p + np.linalg.lstsq(R, h - R @ p, rcond=None)[0]
    assert np.allclose(R @ q, h, atol=1e-13) and q.min() > 1e-3, "no consistent masses"
    return q


def formal(ctx, edges, seed, spread=0.6, amp=0.05, special=()):
    """Random Hermitian data with the given support. special: list of (event, probability)."""
    rng = np.random.default_rng(seed)
    n = sum(map(len, ctx))
    p = np.zeros(n)
    for c in ctx:
        w = 1 + spread * (rng.random(len(c)) - 0.5)
        fix = {i: v for i, v in special if i in c}
        for k, i in enumerate(c):
            p[i] = w[k]
        rest = [i for i in c if i not in fix]
        p[rest] *= (1 - sum(fix.values())) / p[rest].sum()
        for i, v in fix.items():
            p[i] = v
    edges = [tuple(sorted(e)) for e in edges]
    p = consistent(ctx, edges, p, [i for i, v in special])
    X = np.diag(p).astype(complex)
    for a, b in itertools.combinations(range(3), 2):
        A, B = ctx[a], ctx[b]
        es = [(i, j) for i in A for j in B if (min(i, j), max(i, j)) in set(edges)]
        M = np.zeros((len(A) + len(B), len(es)))
        for k, (i, j) in enumerate(es):
            M[A.index(i), k] = 1
            M[len(A) + B.index(j), k] = 1
        rhs = np.concatenate([p[A], p[B]])
        x, *_ = np.linalg.lstsq(M, rhs, rcond=None)
        assert np.allclose(M @ x, rhs, atol=1e-12), "marginals impossible on this support"
        u, s, vt = np.linalg.svd(M)
        null = vt[(s > 1e-9).sum() :]
        x = x + amp * rng.standard_normal(len(null)) @ null
        y = amp * rng.standard_normal(len(null)) @ null
        for k, (i, j) in enumerate(es):
            X[i, j] = x[k] + 1j * y[k]
            X[j, i] = x[k] - 1j * y[k]
    return Config(ctx, edges, X, f"formal seed {seed}")


def random_graph(sizes, lo, hi, seed, tries=400000, maximal=False, distinct=False):
    """Triangle-free tripartite graph with all six directed degrees in [lo,hi] by annealing."""
    rng = random.Random(seed)
    ctx, k = [], 0
    for s in sizes:
        ctx.append(list(range(k, k + s)))
        k += s
    n = k
    where = [c for c, x in enumerate(ctx) for _ in x]
    nb = [[set(), set(), set()] for _ in range(n)]

    def cost():
        t = 0
        for i in range(n):
            for c in range(3):
                if c != where[i]:
                    d = len(nb[i][c])
                    t += 3 * (max(0, lo - d) + max(0, d - hi))
        for i in ctx[0]:
            for j in nb[i][1]:
                t += 4 * len(nb[i][2] & nb[j][2])
        if maximal:
            for a, b in ((0, 1), (0, 2), (1, 2)):
                c = 3 - a - b
                for i in ctx[a]:
                    for j in ctx[b]:
                        if j not in nb[i][b] and not nb[i][c] & nb[j][c]:
                            t += 1
        if distinct:
            for a in range(3):
                for i, j in itertools.combinations(ctx[a], 2):
                    for c in range(3):
                        if c != a and nb[i][c] == nb[j][c]:
                            t += 2
        return t

    def toggle(i, j):
        a, b = where[i], where[j]
        if j in nb[i][b]:
            nb[i][b].discard(j)
            nb[j][a].discard(i)
        else:
            nb[i][b].add(j)
            nb[j][a].add(i)

    pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if where[i] != where[j]]
    for i, j in pairs:
        if rng.random() < 0.3:
            toggle(i, j)
    cur = cost()
    temp = 2.0
    import math

    for step in range(tries):
        if cur == 0:
            break
        temp = max(0.15, 2.0 * (1 - step / tries))
        move = [rng.choice(pairs)]
        if rng.random() < 0.5:
            i, j = move[0]
            same = [e for e in pairs if (e[0] == i) != (e[1] == j) and where[e[0]] == where[i] and where[e[1]] == where[j]]
            move.append(rng.choice(same))
        for e in move:
            toggle(*e)
        new = cost()
        if new <= cur or rng.random() < math.exp((cur - new) / temp):
            cur = new
        else:
            for e in move:
                toggle(*e)
    if cur:
        return None
    edges = [(i, j) for i, j in pairs if j in nb[i][where[j]]]
    return ctx, edges


if __name__ == "__main__":
    import sys, time

    t = time.time()
    for seed in range(3):
        g = random_graph((10, 10, 11), 3, 5, seed, tries=20000)
        print(seed, g and len(g[1]), round(time.time() - t, 1))
        if g:
            c = formal(*g, seed)
            print(sorted(set(np.round(np.linalg.eigvalsh(c.X), 3)))[:4])
