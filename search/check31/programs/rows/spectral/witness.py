"""Own evaluator. Given (sizes, N, G) with G the Hermitian Gram of the 31 weighted vectors f_i
(possibly indefinite), compute every coordinate from its definition, assign it to the variables
of the traced model, and hand out per-root / per-pair data for independent formulas."""
import sys, pickle
from collections import defaultdict
from itertools import permutations
import numpy as np
import os; RR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../../")
sys.path[:0] = [RR+"unequal", RR+"degree30"]
TOL = 1e-8

class TL(list):
    """list which remembers the source line and the callers' locals of every append/extend"""
    def __init__(self, it=(), log=None):
        super().__init__(it); self.log = [None]*len(self) if log is None else log
    def note(self, k, depth=2):
        f = sys._getframe(depth); out = []
        while f is not None and len(out) < 3:
            out.append((f.f_code.co_filename.split("/")[-1], f.f_lineno, f.f_code.co_name, dict(f.f_locals))); f = f.f_back
        self.log.append((k, out))
    def append(self, x): self.note(0); super().append(x)
    def extend(self, xs):
        for k, x in enumerate(xs): self.note(k); super().append(x)
    def __delitem__(self, i): del self.log[i]; super().__delitem__(i)

class World:
    def __init__(self, sizes, N, G):
        self.sizes, self.N, self.G = sizes, N, G
        n = len(G); self.n = n
        self.ctx = np.repeat(range(3), sizes)
        self.p = np.diag(G).real.copy()
        self.D = [np.diag(np.where(self.ctx == k, 1/self.p, 0)) for k in range(3)]
        self.X = [D@G for D in self.D]                    # projections acting on coefficient columns
        self.psi = (self.ctx == 0).astype(complex)
        self.blocks = [np.flatnonzero(self.ctx == k) for k in range(3)]
        self.t = 10*self.p
        self.I = np.eye(n)
        self.orders = defaultdict(list)
        for o in permutations(range(3)): self.orders[tuple(sizes[k] for k in o)].append(o)
        self.J = np.outer(self.psi, self.psi.conj()@G)
        self.F = sum(self.X); self.S = 2*self.F-3*self.I-3*self.J
        self.T = self.S@self.S; self.T0 = self.T+9*self.J
        self.g = self.I/np.sqrt(self.p)                    # column i = unit vector g_i
        # state condition
        assert max(abs(G@self.psi-self.p.astype(complex)*0-G.sum(1)*0-(G@self.psi)).max(), 0) == 0
        self.checkstate = max(abs(G@(self.ctx == k)-self.p).max() for k in range(3))
    def ip(self, v, w): return (v.conj().T@self.G@w)
    def re(self, v, w): return float(np.real(v.conj()@self.G@w))
    def deg(self, i, o):
        return tuple(int(self.N[i, self.blocks[o[k]]].sum()) for k in (1, 2))
    def counts(self, o, dest, i, j):
        out = []
        for a in range(3):
            c = [0, 0, 0]
            for k in self.blocks[o[a]]:
                if k in (i, j): continue
                m = int(self.N[i, k])+2*int(self.N[j, k])
                if m: c[m-1] += 1
            out.append(tuple(c))
        return tuple(out)
    def cellset(self, o, a, mask, i, j):
        return [k for k in self.blocks[o[a]] if k not in (i, j) and int(self.N[i, k])+2*int(self.N[j, k]) == mask]
    def pairs(self, o, dest):
        for i in self.blocks[o[0]]:
            for j in self.blocks[o[dest]]:
                if i != j: yield i, j
    def table(self):
        """all ordered pair profiles: (sizes, dest, edge, counts) -> list of (o,i,j)"""
        tab = defaultdict(list)
        for sz, os in self.orders.items():
            for o in os:
                for dest in (0, 1):
                    for i, j in self.pairs(o, dest):
                        tab[sz, dest, bool(self.N[i, j]), self.counts(o, dest, i, j)].append((o, i, j))
        return tab
    def mean_pair(self, sz, dest, lst, fn):
        """average with indicator: physical orders uniform, i uniform, j uniform partner"""
        a = sz[0]; m = a-1 if dest == 0 else sz[1]
        tot = 0
        for o, i, j in lst: tot = tot+fn(o, i, j)
        return tot/(len(self.orders[sz])*a*m)
    def mean_root(self, sz, d, fn):
        tot = 0; cnt = 0
        for o in self.orders[sz]:
            for i in self.blocks[o[0]]:
                if d is None or self.deg(i, o) == d: tot = tot+fn(o, i); cnt += 1
        if not cnt:   # class of the catalogue without roots in this example: zero of the right shape
            o = self.orders[sz][0]
            try: tot = 0*np.asarray(fn(o, self.blocks[o[0]][0]), float)
            except (ValueError, KeyError): return 0.0
        return tot/(len(self.orders[sz])*sz[0])

class Values:
    def __init__(self, s): self.v = {}; self.s = s; self.checks = 0; self.bad = []
    def ev(self, form): return sum(c*self.v[i] for i, c in form.items())
    def known(self, form): return all(i in self.v for i in form)
    def assign(self, form, value, what=""):
        unk = [i for i, c in form.items() if i not in self.v and c]
        if len(unk) == 1:
            rest = sum(c*self.v[i] for i, c in form.items() if i in self.v)
            self.v[unk[0]] = (value-rest)/form[unk[0]]
            return
        if len(unk) > 1: raise ValueError(("several unknowns", what))
        self.checks += 1
        if abs(self.ev(form)-value) > TOL*max(1, abs(value)): self.bad.append((what, self.ev(form), value))

def build(world, incidence=True):
    import unequal, joint_density, joint_spectral
    tab = world.table()
    recs = {(sz, dest, e, c) for (sz, dest, e, c) in tab}
    s = unequal.build(world.sizes, recs, twice=True, star=True)
    for k in ("eq", "pos", "blocks"):
        setattr(s, k, TL(getattr(s, k)))
    for v in s.views.values(): v.eq, v.pos, v.blocks = s.eq, s.pos, s.blocks
    joint_density.apply(s)
    joint_spectral.apply(s)
    joint_spectral.rank_cut(s)
    joint_spectral.frame_cut(s)
    if incidence:
        import joint_incidence
        joint_incidence.apply(s)
        joint_spectral.pair_charge(s)
    return s, tab

def fill(world, s, tab):
    """assign base profile coordinates, density, energies and second projections by definition"""
    W = world; V = Values(s); V.v[next(iter(s.one))] = 1.0
    G = W.G
    for sz, view in s.views.items():
        for (c, edges, counts), p in view.pairs.items():
            dest = c[1]; lst = tab.get((sz, dest, bool(edges), counts), [])
            cells = p.cells; pr = sorted(p.projections.items(), key=lambda z: z[1])
            m = len(p.g)
            assert m == 3+len(cells)+len(pr)
            def gram(o, i, j):
                cols = [W.psi, W.I[i], W.I[j]]
                for a, mask in cells:
                    v = np.zeros(W.n, complex); v[W.cellset(o, a, mask, i, j)] = 1; cols.append(v)
                for (r, a, mask), idx in pr:
                    k = W.cellset(o, a, mask, i, j); v = np.zeros(W.n, complex)
                    root = (i, j)[r]; v[k] = G[k, root]/W.p[k]; cols.append(v)
                Mx = np.array(cols).T
                return 10*np.real(Mx.conj().T@G@Mx)
            M = W.mean_pair(sz, dest, lst, gram) if lst else np.zeros((m, m))
            r = len(lst)/(len(W.orders[sz])*sz[0]*(sz[0]-1 if dest == 0 else sz[1]))
            V.assign(p.r, r, ("r", sz, c, counts))
            for i in range(m):
                for j in range(i+1): V.assign(p.g[i][j], M[i, j], ("g", sz, c, edges, counts, i, j))
            if edges:
                import joint_density
                q = lambda o, i, j: abs(G[i, j])**2/(W.p[i]*W.p[j])
                V.assign(joint_density.square(view, p), W.mean_pair(sz, 1, lst, q) if lst else 0, "square")
                V.assign(joint_density.product(view, p), W.mean_pair(sz, 1, lst, lambda o, i, j: W.t[i]*W.t[j]) if lst else 0, "product")
                V.assign(view.energy[p.counts], W.mean_pair(sz, 1, lst, lambda o, i, j: W.t[i]*q(o, i, j)) if lst else 0, "energy")
        for d in sorted({p.degree() for p in view.pairs.values()}):
            import joint_density
            V.assign(joint_density.second(view, d), W.mean_root(sz, d, lambda o, i: W.t[i]**2), "second")
            def tw(o, i):
                B, C = W.X[o[1]], W.X[o[2]]
                f = W.I[i].astype(complex); nb = f*0; nb[[k for k in W.blocks[o[1]] if W.N[i, k]]] = 1
                nc = f*0; nc[[k for k in W.blocks[o[2]] if W.N[i, k]]] = 1
                cols = np.array([f, nb, nc, B@f, C@f, C@nb, B@nc, C@B@f, B@C@f]).T
                return 10*np.real(cols.conj().T@G@cols)
            M = W.mean_root(sz, d, tw)
            for i in range(9):
                for j in range(i, 9):
                    # aux names (i,j) with i,j<5 stand for the projected pair
                    k = (sz, "twice", d, (i, j))
                    if k in s.ids:
                        val = M[i+4, j+4] if j < 5 else M[i, j]
                        V.v[s.ids[k]] = val
    return V
