"""Own evaluator: formal (10,10,11) examples and direct averages. No code of the author is used for the values."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.dont_write_bytecode = True
import numpy as np
from itertools import permutations
from collections import defaultdict
import os; R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../../unequal")
sys.path.insert(0, R)
HERE = "."

class Example:
    """Graph (bit masks) with random formal Hermitian data (indefinite): only identities can be tested."""
    def __init__(self, masks, seed, sizes=(10, 10, 11), zero=3, G=None):
        rng = np.random.default_rng(seed)
        n = sum(sizes); self.n = n; self.sizes = sizes
        st = np.cumsum((0,) + tuple(sizes))
        self.ctx = [list(range(st[k], st[k + 1])) for k in range(3)]
        self.col = [k for k in range(3) for _ in range(sizes[k])]
        self.N = [set(j for j in range(n) if m >> j & 1) for m in masks]
        if G is None:
            p = np.zeros(n)
            for c in self.ctx:
                x = rng.uniform(.7, 1.2, len(c)); p[c] = x / x.sum()
            G = np.diag(p).astype(complex)
            for a in range(3):
                for b in range(a + 1, 3):
                    E = [(i, j) for i in self.ctx[a] for j in self.ctx[b] if j in self.N[i]]
                    for trial in range(50):
                        kill = set(rng.choice(len(E), zero, replace=False)) if zero else set()
                        F = [e for k, e in enumerate(E) if k not in kill]
                        rows = self.ctx[a] + self.ctx[b]; ix = {v: k for k, v in enumerate(rows)}
                        M = np.zeros((len(rows), len(F)))
                        for k, (i, j) in enumerate(F): M[ix[i], k] = M[ix[j], k] = 1
                        rhs = p[rows]
                        x0 = np.linalg.lstsq(M, rhs, rcond=None)[0]
                        if abs(M @ x0 - rhs).max() < 1e-10: break
                    else: raise ValueError("no flow")
                    u, sv, vt = np.linalg.svd(M); rk = (sv > 1e-9).sum(); null = vt[rk:]
                    re = x0 + null.T @ rng.normal(0, .03, len(null)); im = null.T @ rng.normal(0, .03, len(null))
                    for k, (i, j) in enumerate(F):
                        G[i, j] = re[k] + 1j * im[k]; G[j, i] = np.conj(G[i, j])
        self.G = G; self.p = np.real(np.diag(G)).copy()
        for c in self.ctx:
            assert abs(G[:, c].sum(1) - self.p).max() < 1e-9
        self.f = np.eye(n, dtype=complex)
        self.psi = np.zeros(n, complex); self.psi[self.ctx[0]] = 1
        self.orders = defaultdict(list)
        for q in permutations(range(3)):
            self.orders[tuple(sizes[k] for k in q)].append(q)
        self.L2 = np.abs(G) ** 2 / np.outer(self.p, self.p)     # |<g_i,g_j>|^2
    def ip(self, x, y): return float(np.real(np.conj(x) @ self.G @ y))
    def cip(self, x, y): return complex(np.conj(x) @ self.G @ y)
    def proj(self, events, x):
        events = list(events); out = np.zeros(self.n, complex)
        if events: out[events] = (self.G[events] @ x) / self.p[events]
        return out
    def S(self, events):
        out = np.zeros(self.n, complex); out[list(events)] = 1; return out
    def deg(self, i, a, b, c):
        return len(self.N[i] & set(self.ctx[b])), len(self.N[i] & set(self.ctx[c]))
    def samples(self, o, dest):
        """physical order (a,b,c), i in a, j partner; own type label with the cells"""
        for q in self.orders[o]:
            A, B, C = (self.ctx[k] for k in q)
            for i in A:
                for j in (B if dest else A):
                    if j == i: continue
                    cells = {}; counts = []
                    for k, U in enumerate((A, B, C)):
                        row = []
                        for mask in (1, 2, 3):
                            ys = [y for y in U if y != i and y != j and (y in self.N[i]) + 2 * (y in self.N[j]) == mask]
                            row.append(len(ys))
                            if ys: cells[k, mask] = ys
                        counts.append(tuple(row))
                    yield q, i, j, (o, dest, j in self.N[i], tuple(counts)), cells
    def total(self, o, dest): return len(self.orders[o]) * o[0] * (o[1] if dest else o[0] - 1)
    def types(self):
        out = set()
        for o in self.orders:
            for dest in (0, 1):
                for _, _, _, t, _ in self.samples(o, dest): out.add(t)
        return out

def graphs(name):
    return [list(map(int, l.split())) for l in open(name)]
