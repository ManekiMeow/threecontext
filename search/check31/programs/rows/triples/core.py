"""Own evaluator: labelled formal data on a (10,10,11) graph, and the value of every
model coordinate computed from its definition. Nothing here is taken from the
author's control scripts; only the model builders themselves are imported.

Vectors are coefficient columns in the 31 vectors f_i. G[i,j] = <f_i,f_j> (antilinear
in the first slot). Averages: physical orders with the requested sizes, uniform root,
uniform partner."""
import sys
from collections import defaultdict
from itertools import permutations
import numpy as np

import os; R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../../unequal")
sys.path.insert(0, R)
from unequal import Form, build            # noqa: E402

CTX = [list(range(0, 10)), list(range(10, 20)), list(range(20, 31))]
SIDE = [0] * 10 + [1] * 10 + [2] * 11


def load(path):
    out = []
    for line in open(path):
        m = [int(x, 16) for x in line.split()]
        if len(m) == 31:
            out.append([frozenset(j for j in range(31) if m[i] >> j & 1) for i in range(31)])
    return out


def known_graph():
    """The fixed support described in the note of the author's control (graph only)."""
    N = [set() for _ in range(31)]

    def link(i, j):
        N[i].add(j)
        N[j].add(i)
    for i, k in enumerate([5, 4, 4] + [3] * 7):
        for j in range(k):
            link(i, 10 + (i + j) % 10)
    for h, (k, l) in enumerate([(4, 4)] * 6 + [(3, 5), (4, 3), (3, 4), (4, 4), (5, 3)]):
        for j in range(k):
            link(20 + h, (h + j + 1) % 10)
        for j in range(l):
            link(20 + h, 10 + (h - j) % 10)
    return [frozenset(x) for x in N]


def masses(rng, extreme=False):
    """p_i in (0,1/9], sum one in each context."""
    p = np.zeros(31)
    for c in CTX:
        n = len(c)
        while True:
            if extreme and rng.random() < 0.5:
                D = np.zeros(n)
                D[rng.choice(n, n - 9, replace=False)] = 0.97
                D += 0.03 * (n - 9) / n
            else:
                D = rng.dirichlet(np.full(n, 0.7)) * (n - 9)
            if D.max() < 0.98:
                break
        p[c] = (1 - D) / 9
    return p


def connected(edges, verts):
    adj = defaultdict(set)
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    seen, todo = {verts[0]}, [verts[0]]
    while todo:
        for j in adj[todo.pop()]:
            if j not in seen:
                seen.add(j)
                todo.append(j)
    return len(seen) == len(verts)


def gram(rng, N, p, zeros=3, size=0.05):
    """Hermitian G supported on the edges, all cross blocks with row sums p."""
    G = np.diag(p).astype(complex)
    gone = []
    for x in range(3):
        for y in range(x + 1, 3):
            edges = [(i, j) for i in CTX[x] for j in CTX[y] if j in N[i]]
            for _ in range(200):
                if sum(e[2] == (x, y) for e in gone) >= zeros:
                    break
                k = rng.integers(len(edges))
                rest = edges[:k] + edges[k + 1:]
                if connected(rest, CTX[x] + CTX[y]):
                    gone.append((*edges[k], (x, y)))
                    edges = rest
            M = np.zeros((31, len(edges)))
            for k, (i, j) in enumerate(edges):
                M[i, k] = M[j, k] = 1
            rows = CTX[x] + CTX[y]
            M, b = M[rows], p[rows]
            z = size * (rng.normal(size=len(edges)) + 1j * rng.normal(size=len(edges))) + 0.03
            z = z - np.linalg.pinv(M) @ (M @ z - b)
            assert abs(M @ z - b).max() < 1e-12
            for (i, j), v in zip(edges, z):
                G[i, j] = v
                G[j, i] = np.conj(v)
    return G, gone


class Data:
    """ctx: the three physical contexts as lists of indices."""

    def __init__(self, N, p, G, ctx=None):
        self.ctx = ctx = CTX if ctx is None else ctx
        self.n = len(p)
        self.shape = tuple(len(c) for c in ctx)
        self.N, self.p, self.G = N, p, G
        self.M = G / p[:, None]                       # g-coefficients: <f_i,x>/p_i
        self.psi = np.zeros(self.n, complex)
        self.psi[ctx[0]] = 1
        self.sym = [set(c) for c in ctx]
        self.orders = defaultdict(list)
        for q in permutations(range(3)):
            self.orders[tuple(len(ctx[i]) for i in q)].append(q)
        # consistency of the state in the three contexts
        for c in ctx:
            v = np.zeros(self.n, complex)
            v[c] = 1
            assert abs(G @ v - G @ self.psi).max() < 1e-11

    def f(self, i):
        v = np.zeros(self.n, complex)
        v[i] = 1
        return v

    def S(self, s):
        v = np.zeros(self.n, complex)
        v[list(s)] = 1
        return v

    def P(self, s, x):
        """Projection onto the span of the events in s (one context), or a context index."""
        if isinstance(s, int):
            s = self.ctx[s]
        s = list(s)
        out = np.zeros(self.n, complex)
        out[s] = self.M[s] @ x
        return out

    def J(self, x):
        return self.psi * self.dot(self.psi, x)

    def dot(self, x, y):
        return np.vdot(x, self.G @ y)

    def re(self, x, y):
        return self.dot(x, y).real

    def Sop(self, x):
        """S = 2(A+B+C) - 3 I - 3 J."""
        return 2 * sum(self.P(k, x) for k in range(3)) - 3 * x - 3 * self.J(x)

    def deg(self, i, *ctx):
        return tuple(len(self.N[i] & self.sym[c]) for c in ctx)

    def L(self, i, c):
        return self.N[i] & self.sym[c]


def profile(D, q, i, j):
    """Counts and cells of the pair in the local context order q = (A,B,C)."""
    counts, cells = [], {}
    for k, c in enumerate(q):
        row = []
        for mask in (1, 2, 3):
            y = [v for v in D.ctx[c] if v != i and v != j
                 and (v in D.N[i]) + 2 * (v in D.N[j]) == mask]
            row.append(len(y))
            if y:
                cells[k, mask] = y
        counts.append(tuple(row))
    return tuple(counts), cells


def observe(D):
    """All labelled pairs, grouped as (o, dest, edge, counts)."""
    out = defaultdict(list)
    for o, qs in D.orders.items():
        for q in qs:
            for i in D.ctx[q[0]]:
                for dest in (0, 1):
                    for j in D.ctx[q[dest]]:
                        if i == j:
                            continue
                        n, cells = profile(D, q, i, j)
                        out[o, dest, j in D.N[i], n].append((q, i, j, cells))
    return out


def real_example(name):
    """The integer Gram of the weighted vectors f_i of a real GHZ example (input data only)."""
    import control
    from audit_h33 import h33, refined_h33
    sizes, g = {"h33": h33, "asymmetric": control.asymmetric_h33, "refined": refined_h33}[name]()
    g = np.array([[float(x) for x in row] for row in g])
    ctx, start = [], 0
    for k in sizes:
        ctx.append(list(range(start, start + k)))
        start += k
    g = g / g.diagonal()[ctx[0]].sum()
    p = g.diagonal().copy()
    N = [frozenset(j for c in ctx if i not in c for j in c if abs(g[i, j]) > 1e-13) for i in range(start)]
    assert np.linalg.eigvalsh(g).min() > -1e-13
    return Data(N, p, g.astype(complex), ctx)


def maximal(D):
    """Triangle free, and every nonedge between contexts has a common neighbour."""
    side = {i: k for k, c in enumerate(D.ctx) for i in c}
    free = all(not D.N[i] & D.N[j] for i in range(D.n) for j in D.N[i])
    full = all(D.N[i] & D.N[j] for i in range(D.n) for j in range(D.n)
               if side[i] != side[j] and j not in D.N[i])
    return free, full


class Values:
    def __init__(self, D, s):
        self.D, self.s = D, s
        self.v = {0: 1.0}
        self.names = {}
        self.checked = defaultdict(int)
        self.worst = 0.0

    def __call__(self, form):
        t = 0.0
        for i, c in form.items():
            if c:
                t += c * self.v[i]
        return t

    def mat(self, block):
        return np.array([[self(x) for x in row] for row in block])

    def put(self, form, x, tag=""):
        todo = [(i, c) for i, c in form.items() if c and i not in self.v]
        if len(todo) == 1:
            (i, c), = todo
            rest = sum(c2 * self.v[k] for k, c2 in form.items() if c2 and k != i)
            self.v[i] = (x - rest) / c
            return
        assert not todo, (tag, [self.name(i) for i, _ in todo])
        y = self(form)
        err = abs(x - y)
        self.worst = max(self.worst, err / (1 + abs(x)))
        assert err < 1e-8 * (1 + abs(x)), (tag, x, y, [self.name(i) for i in list(form)[:4]])
        self.checked[tag] += 1

    def name(self, i):
        if len(self.names) != len(self.s.ids):
            self.names = {k: n for n, k in self.s.ids.items()}
        return self.names.get(i, i)
