"""Direct evaluation of the coordinates of the joint model on a formal configuration.
A configuration: graph on 10+10+11 events (or other sizes), complex Hermitian Gram matrix of the weighted
events f_k with every state equation satisfied (indefinite in general).
Everything here is computed from the definitions in MODEL.md / JOINT*.md; no code of the author is used."""
from itertools import permutations
from collections import defaultdict
import numpy as np


class Conf:
    def __init__(self, nb, contexts, seed=0, spread=.3, zero=0.0, gram=None, real=False):
        """nb = list of adjacency bit masks, contexts = list of three lists of events."""
        self.con = [list(c) for c in contexts]
        self.n = n = sum(map(len, contexts))
        self.nb = nb
        self.E = np.array([[nb[i] >> j & 1 for j in range(n)] for i in range(n)], bool)
        self.ctx = [None]*n
        for k, c in enumerate(self.con):
            for i in c:
                self.ctx[i] = k
        self.sizes = tuple(len(c) for c in self.con)
        if gram is None:
            gram = self.random_gram(seed, spread, zero, real)
        self.G = gram                       # (n+1)x(n+1), last index = state
        self.p = np.real(np.diag(gram))[:n].copy()
        self.t = 10*self.p
        self.N = [[[z for z in self.con[k] if self.E[i, z]] for k in range(3)] for i in range(n)]
        # projection matrices on coefficient vectors
        self.P = []
        for c in self.con:
            M = np.zeros((n+1, n+1), complex)
            for k in c:
                M[k] = gram[k]/self.p[k]
            self.P.append(M)
        self.I = np.eye(n+1, dtype=complex)
        self.f = self.I                      # f[i] = unit coefficient vector
        self.psi = self.I[n]

    def random_gram(self, seed, spread, zero, real):
        rng = np.random.default_rng(seed)
        n = self.n
        p = np.zeros(n)
        for c in self.con:
            w = 1 + spread*rng.uniform(-1, 1, len(c))
            p[c] = w/w.sum()
        G = np.zeros((n+1, n+1), complex)
        for i in range(n):
            G[i, i] = G[i, n] = G[n, i] = p[i]
        G[n, n] = 1
        for a in range(3):
            for b in range(a+1, 3):
                X, Y = self.con[a], self.con[b]
                ed = [(i, j) for i in X for j in Y if self.E[i, j]]
                M = np.zeros((len(X)+len(Y), len(ed)))
                for k, (i, j) in enumerate(ed):
                    M[X.index(i), k] = 1
                    M[len(X)+Y.index(j), k] = 1
                rhs = np.concatenate([p[X], p[Y]]).astype(complex)
                x = rng.normal(0, .06, len(ed)) + (0 if real else 1j)*rng.normal(0, .06, len(ed))
                x = x + .1/3
                sol = np.linalg.lstsq(M, rhs - M@x, rcond=None)[0]
                x = x + sol
                assert abs(M@x-rhs).max() < 1e-12, "state equations not solvable"
                for (i, j), v in zip(ed, x):
                    G[i, j] = v
                    G[j, i] = np.conj(v)
        return G

    # ---- vectors as coefficient columns
    def ip(self, U, V):
        """10 Re <u,v> for two lists of coefficient vectors (columns)."""
        return 10*np.real(np.conj(U).T @ self.G @ V)

    def cip(self, u, v):
        return np.conj(u) @ self.G @ v

    def sumf(self, S):
        v = np.zeros(self.n+1, complex)
        v[list(S)] = 1
        return v

    def proj(self, S, v):
        """projection of v to the span of the events S (one context)"""
        out = np.zeros(self.n+1, complex)
        w = self.G @ v
        for k in S:
            out[k] = w[k]/self.p[k]
        return out


def orders():
    return list(permutations(range(3)))


class Tables:
    """All instances (physical order, root, partner) with their profiles, plus averaged pair Grams."""

    def __init__(self, cf):
        self.cf = cf
        self.count = defaultdict(int)          # number of physical orders per size tuple
        for o in orders():
            self.count[self.size(o)] += 1
        self.pairs = defaultdict(list)         # (sizes,dest,edge,counts) -> [(o,i,j)]
        self.roots = defaultdict(list)         # (sizes,d) -> [(o,i)]
        self.cells = {}
        for o in orders():
            A, B, C = (cf.con[k] for k in o)
            sz = self.size(o)
            for i in A:
                self.roots[sz, self.deg(o, i)].append((o, i))
                for j in A + B:
                    if i == j:
                        continue
                    key, cells = self.profile(o, i, j)
                    self.pairs[key].append((o, i, j))
                    self.cells[o, i, j] = cells
        self._gram = {}

    def size(self, o):
        return tuple(self.cf.sizes[k] for k in o)

    def deg(self, o, i, own=0):
        """degrees of i towards the two other contexts in the order in which they occur in o"""
        return tuple(len(self.cf.N[i][k]) for k in o if k != self.cf.ctx[i])

    def profile(self, o, i, j):
        cf = self.cf
        dest = 0 if cf.ctx[j] == o[0] else 1
        counts, cells = [], {}
        for k in range(3):
            row = [0, 0, 0]
            for z in cf.con[o[k]]:
                if z == i or z == j:
                    continue
                m = int(cf.E[i, z]) + 2*int(cf.E[j, z])
                if m:
                    row[m-1] += 1
                    cells.setdefault((k, m), []).append(z)
            counts.append(tuple(row))
        return (self.size(o), dest, bool(cf.E[i, j]), tuple(counts)), cells

    def norm(self, sizes, dest=None):
        """number of samples: physical orders x roots (x partners)"""
        n = self.count[sizes]*sizes[0]
        if dest is not None:
            n *= sizes[1] if dest else sizes[0]-1
        return n

    @staticmethod
    def labels(key):
        """column labels of the pair Gram in the order used for every profile"""
        sizes, dest, edge, counts = key
        lab = ["psi", ("f", 0), ("f", 1)]
        cells = [(k, m) for k in range(3) for m in (1, 2, 3) if counts[k][m-1]]
        lab += [("c", k, m) for k, m in cells]
        for k, m in cells:
            if k == 0 or (k == 1 and dest):
                continue
            for r in (0, 1):
                if m >> r & 1:
                    lab.append(("p", r, k, m))
        return lab

    def vectors(self, key, inst):
        cf = self.cf
        o, i, j = inst
        cells = self.cells[inst]
        V = []
        for l in self.labels(key):
            if l == "psi":
                V.append(cf.psi)
            elif l[0] == "f":
                V.append(cf.f[(i, j)[l[1]]])
            elif l[0] == "c":
                V.append(cf.sumf(cells[l[1:]]))
            else:
                V.append(cf.proj(cells[l[2:]], cf.f[(i, j)[l[1]]]))
        return np.array(V).T

    def gram(self, key):
        """averaged Gram matrix (scale 10) of a profile; zero if it does not occur"""
        if key not in self._gram:
            lab = self.labels(key)
            M = np.zeros((len(lab), len(lab)))
            for inst in self.pairs.get(key, ()):
                V = self.vectors(key, inst)
                M += self.cf.ip(V, V)
            self._gram[key] = lab, M/self.norm(key[0], key[1])
        return self._gram[key]

    def avg(self, key, fn):
        """average of fn(o,i,j) times the indicator of the profile"""
        return sum(fn(*x) for x in self.pairs.get(key, ()))/self.norm(key[0], key[1])

    def ravg(self, sizes, d, fn):
        """average of fn(o,i) over the roots times the indicator of the degree"""
        return sum(fn(*x) for x in self.roots.get((sizes, d), ()))/self.norm(sizes)
