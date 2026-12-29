"""Evaluate every row of joint_counts, joint_screen, joint_strength on own formal examples and compare with
directly computed quantities. usage: ev_rows.py graphfile index seed"""
import sys, time
from ev_core import *
from fractions import Fraction as Q
from math import comb
import inspect
t0 = time.time()
gfile, idx, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
ex = Example(graphs(gfile)[idx], seed)
types = ex.types()

import unequal, joint_counts, joint_density, joint_middle, joint_spectral, joint_swapped, joint_incidence
import joint_refine, joint_population, joint_covariance, joint_screen, joint_strength

class Rec(list):
    def _tag(self):
        f = sys._getframe(2); out = []
        while f is not None and len(out) < 4:
            out.append((f.f_code.co_filename.split('/')[-1], f.f_lineno)); f = f.f_back
        return out
    def __init__(self, data=()): super().__init__(data); self.log = []
    def append(self, x): self.log.append((self._tag(), x)); super().append(x)
    def extend(self, xs):
        tag = self._tag()
        for x in xs: self.log.append((tag, x)); super().append(x)

s = unequal.build((10, 10, 11), types, twice=True, star=True)
base_eq = list(s.eq)
s.dedup = lambda: None
REC = {}
def run(name, f, *a, **k):
    s.pos, s.eq, s.blocks = Rec(), Rec(), Rec()
    out = f(s, *a, **k)
    REC[name] = (s.pos, s.eq, s.blocks); return out
run("counts", joint_counts.apply, 3, 5)
run("density", joint_density.apply); run("middle", joint_middle.apply); run("spectral", joint_spectral.apply)
run("swapped", joint_swapped.apply); run("incidence", joint_incidence.apply)
# joint_refine etc. need view.blocks as the live list
for v in s.views.values(): v.blocks = []
run("population", joint_population.apply, "full"); run("covariance", joint_covariance.apply, "full")
run("screen", joint_screen.apply, 3, 5)
run("floors", joint_strength.floors); run("projected", joint_strength.projected, "full")
print("built", round(time.time() - t0, 1), "types", len(types), "ids", len(s.ids), flush=True)

# ---------- values by own code
val = {0: 1.0}
names = {i: k for k, i in s.ids.items()}
checks = defaultdict(int); worst = defaultdict(float)
def ev(form):
    return sum(c * val[i] for i, c in form.items() if c)
def put(form, x, tag="shared"):
    unk = [i for i, c in form.items() if c and i not in val]
    if len(unk) == 1:
        i = unk[0]; val[i] = (x - sum(c * val[j] for j, c in form.items() if c and j != i)) / form[i]; return
    if unk: raise KeyError([names[i] for i in unk])
    d = abs(ev(form) - x); checks[tag] += 1; worst[tag] = max(worst[tag], d)
    if d > 1e-8: raise AssertionError((tag, d, x, [names[i] for i in form][:5]))

D = defaultdict(lambda: defaultdict(float))    # per type direct averages
info = {}
for o in ex.orders:
    a, b, c = o
    for dest in (0, 1):
        tot = ex.total(o, dest)
        for q, i, j, t, cells in ex.samples(o, dest):
            p = s.views[o].pairs[(0, dest), ((0, 1),) if t[2] else (), t[3]]
            cols = [ex.psi, ex.f[i], ex.f[j]] + [ex.S(cells[k]) for k in p.cells]
            req = {k: key for key, k in p.projections.items()}
            for k in range(len(cols), len(p.g)):
                r, side, mask = req[k]
                cols.append(ex.proj(cells[side, mask], ex.f[(i, j)[r]]))
            V = np.array(cols).T
            gram = np.real(V.conj().T @ ex.G @ V)
            d = D[t]
            d["r"] += 1 / tot; d["g"] = d["g"] + 10 * gram / tot
            d["prod"] += 100 * ex.p[i] * ex.p[j] / tot
            d["ii"] += 100 * ex.p[i] ** 2 / tot; d["jj"] += 100 * ex.p[j] ** 2 / tot
            info[t] = p
for t, d in D.items():
    p = info[t]
    put(p.r, d["r"], "p.r")
    for u in range(len(p.g)):
        for v in range(len(p.g)): put(p.g[u][v], d["g"][u, v], "p.g")
# base equations of the author vanish (checks the reading of the columns)
def known(form): return all(i in val for i, c in form.items() if c)
nb = 0
for row in base_eq:
    if known(row):
        nb += 1; assert abs(ev(row)) < 1e-7, ("base", ev(row))
print("base equations with known coordinates", nb, "of", len(base_eq))
for t, d in D.items():
    o, dest, edge, n = t; p = info[t]
    put(joint_spectral.pair(s, o, p, "product"), d["prod"], "product")
    put(joint_covariance.moment(s, o, p), d["ii"], "second_i")
    put(joint_covariance.moment(s, o, p, True), d["jj"], "second_j")
RT = defaultdict(lambda: defaultdict(float))
Qval = 0.0
for o in ex.orders:
    a, b, c = o
    for q in ex.orders[o]:
        A, B, C = (ex.ctx[k] for k in q)
        for i in A:
            d = ex.deg(i, *q); w = 1 / (len(ex.orders[o]) * a); r = RT[o, d]
            SB, SC = ex.S(ex.N[i] & set(B)), ex.S(ex.N[i] & set(C)); fi = ex.f[i]
            Bf, Cf = ex.proj(B, fi), ex.proj(C, fi)
            lead = [fi, SB, SC, Bf, Cf, ex.proj(C, SB), ex.proj(B, SC), ex.proj(C, Bf), ex.proj(B, Cf)]
            V = np.array(lead).T; PV = np.array([ex.proj(A, x) for x in lead]).T
            r["r"] += w; r["t"] += 10 * ex.p[i] * w; r["second"] += 100 * ex.p[i] ** 2 * w
            r["T"] = r["T"] + 100 * w * np.real(V.conj().T @ ex.G @ V)
            r["A"] = r["A"] + 100 * w * np.real(PV.conj().T @ ex.G @ PV)
            for h in ("m",): r["m"] += w * 10 * sum(ex.p[x] for x in ex.N[i] & set(B))
Qval = sum(ex.L2[i, j] for x in range(3) for y in range(3) if x != y for i in ex.ctx[x] for j in ex.ctx[y])
for (o, d), r in RT.items():
    for h in ("r", "t", "second", "m"): put(joint_spectral.root(s, o, d, h), r[h], "root " + h)
# squared overlaps: feed root q = E ind sum_j |<g_i,g_j>|^2 over the second context
for o in ex.orders:
    for (o2, d), r in RT.items():
        if o2 != o: continue
        x = sum(ex.L2[i, j] for q in ex.orders[o] for i in ex.ctx[q[0]] if ex.deg(i, *q) == d for j in ex.ctx[q[1]]) / (len(ex.orders[o]) * o[0])
        put(joint_spectral.root(s, o, d, "q"), x, "root q")
# edge table 100 E[ind Re conj(x_a) x_b], columns (g_j^*g_i, sqrt(p_i p_j), g_j^*(1-A)Bg_i, g_j^*(1-A)Cg_i, g_j^*CBg_i)
ET = defaultdict(lambda: np.zeros((5, 5)))
for o in ex.orders:
    a, b, c = o; tot = ex.total(o, 1)
    for q in ex.orders[o]:
        A, B, C = (ex.ctx[k] for k in q)
        for i in A:
            gi = ex.f[i] / ex.p[i] ** .5
            u, v = ex.proj(B, gi), ex.proj(C, gi)
            U, W = u - ex.proj(A, u), v - ex.proj(A, v); z = ex.proj(C, u)
            for j in ex.N[i] & set(B):
                gj = ex.G[j] / ex.p[j] ** .5
                x = np.array([gj @ gi, (ex.p[i] * ex.p[j]) ** .5, gj @ U, gj @ W, gj @ z])
                ET[o, ex.deg(i, *q), ex.deg(j, q[1], q[0], q[2])] += 100 / tot * np.real(np.outer(x.conj(), x))
assert set(ET) == set(s.incidence_edges)
for key, X in ET.items():
    for i in range(5):
        for j in range(5): put(s.incidence_edges[key][i][j], X[i, j], "edge table")
# incidence tables
for (o, d), (T, A, Rm) in s.incidence_parts.items():
    r = RT[o, d]
    def rec(M, X, tag):
        todo = [(i, j) for i in range(9) for j in range(9)]
        for sweep in range(3):
            left = []
            for i, j in todo:
                try: put(M[i][j], X[i, j], tag)
                except KeyError: left.append((i, j))
            todo = left
        return todo
    e1 = rec(T, r["T"], "T"); e2 = rec(A, r["A"], "A")
    if e1 or e2: print("unresolved", o, d, e1, e2)
# swap coordinates, own definition: 10 E[ind |<g_j,S_B(i)>|^2], 10 E[ind Re <g_j,S_B>conj<g_j,S_C>]
def cl(x): return tuple(min(4, max(3, t)) for t in x)
SW = defaultdict(lambda: np.zeros(2))
for o in ex.orders:
    a, b, c = o; tot = ex.total(o, 0)
    for q, i, j, t, cells in ex.samples(o, 0):
        B, C = set(ex.ctx[q[1]]), set(ex.ctx[q[2]])
        x = np.vdot(ex.f[j], ex.G @ ex.S(ex.N[i] & B)) / ex.p[j] ** .5
        y = np.vdot(ex.f[j], ex.G @ ex.S(ex.N[i] & C)) / ex.p[j] ** .5
        com = (len(ex.N[i] & ex.N[j] & B), len(ex.N[i] & ex.N[j] & C))
        SW[o, (ex.deg(j, *q), com, cl(ex.deg(i, *q)))] += 10 / tot * np.array([abs(x) ** 2, np.real(x * np.conj(y))])
for (o, key), v in SW.items():
    a, b, c = o; h, com, d = key
    k = ("swap", o, 0, key, "norm")
    if com[0]:
        assert k in s.ids; put(s.var(*k), v[0], "swap norm")
    else: assert k not in s.ids and abs(v[0]) < 1e-12
    if all(com):
        other = ((a, c, b), (h[::-1], com[::-1], d[::-1])); order, kk = min((o, key), other)
        put(s.var("swap", order, 0, kk, "mix"), v[1], "swap mix")
    else: assert abs(v[1]) < 1e-12
print("fed", len(val), "of", len(s.ids), "shared checks", dict(checks), "max dev", max(worst.values()), "t", round(time.time() - t0, 1), flush=True)
