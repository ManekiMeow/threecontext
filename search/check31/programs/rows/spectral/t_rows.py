"""Compare every row of the area with an independently computed quantity on a formal example.
usage: t_rows.py seed"""
import pickle, sys, time, numpy as np
from collections import Counter, defaultdict
from functools import lru_cache
from witness import *
import joint_spectral as js
from joint_density import cap as dcap

def load(seed): return World(*pickle.load(open(f"formal{seed}.pkl", "rb")))

class Root:
    """vectors at one root (physical order o, event i)"""
    def __init__(self, W, o, i):
        A, B, C = (W.X[k] for k in o); G = W.G; g = W.g[:, i].astype(complex)
        self.g = g; self.p = W.p[i]; self.t = W.t[i]; self.de = 1-9*W.p[i]
        self.u, self.v = B@g, C@g; self.z, self.w = C@self.u, B@self.v; self.h = g-self.u-self.v
        self.Au, self.Av = A@self.u, A@self.v
        self.Tg, self.T0g = W.T@g, W.T0@g
        self.q, self.q1 = W.re(self.u, self.u), W.re(self.v, self.v)
        self.nb = [k for k in W.blocks[o[1]] if W.N[i, k]]; self.nc = [k for k in W.blocks[o[2]] if W.N[i, k]]
        self.M, self.M1 = 10*W.p[self.nb].sum(), 10*W.p[self.nc].sum()
        self.X = (A, B, C)
    def word(self, w):
        v = self.g
        for c in reversed(w): v = self.X["abc".index(c)]@v
        return v

class Tester:
    def __init__(self, W, s, tab, V):
        self.W, self.s, self.tab, self.V = W, s, tab, V
        self.roots = {}
        self.stat = defaultdict(lambda: [0, 0, 0.0]); self.bad = defaultdict(list)
    def root(self, o, i):
        k = (o, i)
        if k not in self.roots: self.roots[k] = Root(self.W, o, i)
        return self.roots[k]
    def mr(self, sz, d, fn): return self.W.mean_root(sz, d, lambda o, i: fn(self.root(o, i), o, i))
    def mp(self, sz, key, fn):
        dest = key[0]; lst = self.tab.get((sz, *key), [])
        return self.W.mean_pair(sz, dest, lst, lambda o, i, j: fn(self.root(o, i), o, i, j)) if lst else 0
    def gram(self, cols, op=None):
        M = np.array(cols).T
        return np.real(M.conj().T@self.W.G@(M if op is None else op@M))
    def s_ji(self, R, i, j): return self.W.g[:, j].conj()@self.W.G@R.Tg
    def beta(self, R, j, k): return self.W.g[:, j].conj()@self.W.G@(R.u if k == 1 else R.v)
    def compare(self, src, form, want):
        got = np.array([[self.V.ev(x) for x in r] for r in form]) if isinstance(form, list) else self.V.ev(form)
        want = np.array(want, float) if isinstance(form, list) else want
        if isinstance(form, list) and np.ndim(want) == 0 and want == 0: want = np.zeros(got.shape)   # absent pair type
        if isinstance(form, list) and got.shape != np.shape(want):
            self.bad[src].append(("shape", got.shape, np.shape(want))); return
        n = got.size if isinstance(form, list) else 1
        scale = max(1, float(np.max(np.abs(want))) if np.size(want) else 1)
        err = float(np.max(np.abs(got-want)))/scale if n else 0
        st = self.stat[src]; st[0] += 1; st[1] += n; st[2] = max(st[2], err)
        if err > 1e-7: self.bad[src].append((err, got if n < 30 else "", want if n < 30 else ""))

def assign_spectral(T):
    """give every spectral coordinate its value from the definition of its canonical name"""
    W, s, V, tab = T.W, T.s, T.V, T.tab
    one = lambda x: np.real(x)
    def pairval(name, side):
        def fn(R, o, i, j):
            if name == "product": return W.t[i]*W.t[j]
            k = (1 if side == 0 else 2)
            dest = 0 if W.ctx[i] == W.ctx[j] else 1
            if dest: k = 2
            b = T.beta(R, j, k)
            if name == "norm": return abs(b)**2
            if name == "mix": return np.real(np.conj(T.beta(R, j, 1))*T.beta(R, j, 2))
            sj = T.s_ji(R, i, j)
            if name == "path_norm": return abs(sj)**2
            if name == "path_mix": return np.real(np.conj(b)*sj)
        return fn
    rootval = {
        "r": lambda R, o, i: 1, "t": lambda R, o, i: R.t, "q": lambda R, o, i: R.q, "w": lambda R, o, i: R.t*R.q,
        "m": lambda R, o, i: R.M, "y": lambda R, o, i: R.t*R.M, "qm": lambda R, o, i: R.q*R.M, "qm_other": lambda R, o, i: R.q*R.M1,
        "mass2": lambda R, o, i: R.M**2, "mass_mix": lambda R, o, i: R.M*R.M1,
        "K": lambda R, o, i: W.re(R.Au, R.Au), "U": lambda R, o, i: W.re(R.Au, R.Av), "C": lambda R, o, i: W.re(R.z, R.z),
        "X": lambda R, o, i: W.re(R.z, R.w), "diag": lambda R, o, i: R.q**2, "diag_mix": lambda R, o, i: R.q*R.q1,
        "k": lambda R, o, i: W.re(R.Tg, R.Au)-R.de*R.q, "B": lambda R, o, i: W.re(R.X[0]@R.Tg, R.X[0]@R.Tg)-R.de**2}
    T.rootval = rootval; T.pairval = pairval
    for k, idx in s.ids.items():
        if k[0] != "spectral": continue
        if k[1] == "pair":
            _, _, name, dest, sz, counts, side = k
            scale = 2 if name == "product" else 1
            V.v[idx] = T.mp(sz, (dest, False, counts), pairval(name, side))/scale
        elif k[1] == "root":
            _, _, name, sz, d = k
            V.v[idx] = T.mr(sz, d, rootval[name])/js.SCALE[name]
        elif k[1] == "word":
            _, _, sz, d, u = k
            V.v[idx] = T.mr(sz, d, lambda R, o, i: W.re(R.g, R.word(u)))

def functions(T):
    """sources :68, :100, :126 - do the naming functions return the right quantity for every oriented label"""
    W, s, V = T.W, T.s, T.V
    from itertools import product
    n = [0, 0, 0]
    for sz, view in s.views.items():
        for (c, edges, counts), p in view.pairs.items():
            if edges: continue
            dest = c[1]
            for name in ("product", "norm", "norm_other", "mix", "path_norm", "path_mix", "path_mix_other"):
                if dest and name not in ("product", "norm"): continue
                side = int(name.endswith("_other")); base = name.removesuffix("_other")
                f = js.pair(s, sz, p, name)
                if not V.known(f): continue
                T.compare("joint_spectral.py:68", f, T.mp(sz, (dest, False, counts), T.pairval(base, side))); n[0] += 1
        for d in js.degrees(view):
            for name in list(js.SCALE)+["second"]:
                f = js.root(s, sz, d, name)
                if not V.known(f): continue
                T.compare("joint_spectral.py:100", f, T.mr(sz, d, T.rootval.get(name, lambda R, o, i: R.t**2))); n[1] += 1
            for l in range(7):
                for w in product("abc", repeat=l):
                    w = "".join(w)
                    if any(x == y for x, y in zip(w, w[1:])) and l > 3: continue
                    f = js.word(s, sz, d, w)
                    if not V.known(f): continue
                    T.compare("joint_spectral.py:126", f, T.mr(sz, d, lambda R, o, i: W.re(R.g, R.word(w)))); n[2] += 1
    return n

def assign_incidence(T):
    W, s, V = T.W, T.s, T.V
    def cols(R, o, i, j, edge):
        gj = W.g[:, j]; A = R.X[0]
        U = gj.conj()@W.G@(R.u-R.Au); Vv = gj.conj()@W.G@(R.v-R.Av); z = gj.conj()@W.G@R.z
        first = gj.conj()@W.G@(R.g if edge else R.v)
        return np.array([first, np.sqrt(W.p[i]*W.p[j]), U, Vv, z])
    def outer(c): return 100*np.real(np.outer(c.conj(), c))
    for (sz, d, h), g in s.incidence_edges.items():
        tot = np.zeros((5, 5))
        for o in W.orders[sz]:
            back = (o[1], o[0], o[2])
            for i in W.blocks[o[0]]:
                if W.deg(i, o) != d: continue
                for j in W.blocks[o[1]]:
                    if W.N[i, j] and W.deg(j, back) == h: tot += outer(cols(T.root(o, i), o, i, j, True))
        tot /= len(W.orders[sz])*sz[0]*sz[1]
        for a in range(5):
            for b in range(5): V.assign(g[a][b], tot[a, b], ("edge table", sz, d, h, a, b))
    for (sz, d), g in s.incidence_G.items():
        f = lambda R, o, i: sum(outer(cols(R, o, i, j, True)) for j in R.nb)
        M = T.mr(sz, d, f)
        for a in range(5):
            for b in range(5): V.assign(g[a][b], M[a, b], ("G", sz, d, a, b))
    for (sz, d), g in s.incidence_N.items():
        f = lambda R, o, i: sum(outer(cols(R, o, i, j, False)) for j in W.blocks[o[1]] if j not in R.nb)
        M = T.mr(sz, d, f)
        for a in range(5):
            for b in range(5): V.assign(g[a][b], M[a, b], ("N", sz, d, a, b))
    T.cols = cols
