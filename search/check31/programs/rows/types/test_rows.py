"""Own direct values against the rows of joint_population.py, joint_five.presence, joint_edge_totals.py, joint_squares.py.

usage: test_rows.py CASE NUMBER_OF_GRAPHS
"""
import copy
import sys
import time
from collections import Counter
from itertools import combinations
import numpy as np
sys.path.insert(0, ".")
import evalstate as ev
import graph_types as gt
import joint_edge_totals
import joint_five
import joint_population
import joint_squares

case, number = sys.argv[1], int(sys.argv[2])
t0 = time.time()
s = joint_five.base(case)
print(case, "built in", round(time.time() - t0, 1), "s", flush=True)


def shadow():
    c = copy.copy(s)
    c.eq, c.pos, c.blocks = [], [], []
    c.dedup = lambda: None
    return c


n0 = len(s.ids)
S = {}
S["population"] = shadow()
joint_population.apply(S["population"], "full")
gram, centre = joint_population.rows(shadow())
fam = case.removesuffix("55") if case != "34" else ""
S["presence"] = shadow()
if fam:
    joint_five.presence(S["presence"], fam)
S["edges"] = shadow()
joint_edge_totals.apply(S["edges"])
if fam and "Z" not in fam:
    S["squares"] = shadow()
    joint_squares.apply(S["squares"])
assert len(s.ids) == n0, "no new coordinates"
for k, c in S.items():
    print(" ", k, "eq", len(c.eq), "pos", len(c.pos), "blocks", [len(b) for b in c.blocks])
# are the emitted rows present in the model (after its normalization)?


def norm(row, eq=False):
    from math import gcd
    it = sorted((i, x) for i, x in row.items() if x)
    if not it:
        return None
    g = gcd(*(x for _, x in it))
    if eq and it[0][1] < 0:
        g = -g
    return tuple((i, x // g) for i, x in it)


full = shadow()
full.eq, full.pos, full.blocks = list(s.eq), list(s.pos), list(s.blocks)
M = {"eq": {norm(r, True) for r in s.eq}, "pos": {norm(r) for r in s.pos}}
for k, c in S.items():
    if k == "presence":
        continue
    miss = [sum(norm(r, kind == "eq") not in M[kind] for r in getattr(c, kind) if norm(r)) for kind in ("eq", "pos")]
    print("  rows of", k, "absent from the model:", miss)

cmp = Counter()
worst = Counter()
sign = Counter()


def close(kind, a, b):
    cmp[kind] += 1
    e = abs(a - b) / max(1.0, abs(a), abs(b))
    worst[kind] = max(worst[kind], e)
    if e > 1e-9:
        raise SystemExit(("MISMATCH", kind, a, b))


def multiset(kind, rows, direct):
    a, b = sorted(rows), sorted(direct)
    if len(a) != len(b):
        raise SystemExit(("LENGTH", kind, len(a), len(b)))
    for x, y in zip(a, b):
        close(kind, x, y)


rng = np.random.default_rng(20261229)
lines = [x for x in open(sys.argv[3] if len(sys.argv) > 3 else f"{gt.W}/graphs_{case}.txt").read().split("\n") if x]
step = max(1, len(lines) // number)
used = 0
for line in lines[::step][:number]:
    _, N = gt.read(line)
    p, W = ev.weights(N, rng)
    A = ev.Data(N, p, W)
    V = ev.assign(s, A)
    assert V.worst < 1e-9
    used += 1
    phys = ev.physical((10, 10, 11))
    # population data for every labelling of the tens
    tab = []
    for q in phys:
        cls = {}
        for side in range(3):
            for x in A.ctx[q[side]]:
                d = tuple(len(A.lists[x][q[k]]) for k in range(3) if k != side)
                cls.setdefault((side, d), []).append(x)
        tab.append(cls)
    labels = sorted({i for i, j in centre})
    assert all(set(c) <= set(labels) for c in tab)

    def vec(c, i):
        m = c.get(i, [])
        return len(m), 10 * p[m].sum() if m else 0.0, A.summed(m)

    data = [{i: vec(c, i) for i in labels} for c in tab]

    def mean(f):
        return sum(f(d) for d in data) / len(data)

    for i in labels:
        for k in (0, 1):
            close("population first", V(gram[None, (i, k)]), mean(lambda d: d[i][k]))
            close("population first", V(gram[(i, k), None]), mean(lambda d: d[i][k]))
        for j in labels:
            for k in (0, 1):
                for l in (0, 1):
                    close("population second", V(gram[(i, k), (j, l)]), mean(lambda d: d[i][k] * d[j][l]))
            close("population centre", V(centre[i, j]), mean(lambda d: 100 * A.dot(d[i][2], d[j][2]) - d[i][1] * d[j][1]))
    B = S["population"].blocks
    keep = []
    for side in range(3):
        keep += [i for i in labels if i[0] == side][:-1]
    idx = [None] + [(i, k) for i in keep for k in (0, 1)]
    assert len(B[0]) == len(idx) and len(B[1]) == len(keep)

    def val(d, u):
        return 1.0 if u is None else d[u[0]][u[1]]

    G = np.array([[V(x) for x in row] for row in B[0]])
    for a, u in enumerate(idx):
        for b, v in enumerate(idx):
            close("population block", G[a, b], mean(lambda d: val(d, u) * val(d, v)))
    sign["population block eigenvalue >= -1e-9"] += int(np.linalg.eigvalsh(G).min() > -1e-9)
    for a, u in enumerate(keep):
        for b, v in enumerate(keep):
            close("centre block", V(B[1][a][b]), mean(lambda d: 100 * A.dot(d[u][2], d[v][2]) - d[u][1] * d[v][1]))
    # cuts
    direct = []
    for side, n in enumerate((10, 10, 11)):
        ks = [i for i in labels if i[0] == side]
        groups = {frozenset([i]) for i in ks}
        for axis in (0, 1):
            for deg in {i[1][axis] for i in ks}:
                groups.add(frozenset(i for i in ks if i[1][axis] == deg))
        low = frozenset(i for i in ks if min(i[1]) <= 2)
        assert not low
        for g in groups:
            if len(g) == len(ks):
                continue
            for m in range(1, n):
                direct.append(mean(lambda d: (sum(d[i][0] for i in g) - m) * (sum(d[i][0] for i in g) - m - 1)))
    rows = [V(r) for r in S["population"].pos]
    multiset("population cuts", rows, direct)
    assert min(rows) > -1e-9
    # presence
    if fam:
        def number_of(d, g):
            tot = 0
            for (side, deg), v in d.items():
                if g == "X":
                    tot += v[0] * (side == 2 and 5 in deg)
                elif g == "Y":  # target eleven is always the second entry for a ten
                    tot += v[0] * (side != 2 and deg[1] == 5)
                else:
                    tot += v[0] * (side != 2 and deg[0] == 5)
            return tot

        direct = []
        for g in fam:
            direct.append(mean(lambda d: number_of(d, g) - 1))
            for i in labels:
                direct.append(mean(lambda d: (number_of(d, g) - 1) * d[i][0]))
                direct.append(mean(lambda d: (number_of(d, g) - 1) * d[i][1]))
                direct.append(mean(lambda d: (number_of(d, g) - 1) * (10 * d[i][0] - 9 * d[i][1])))
            for j in range(1, 11 if g == "X" else 20):
                direct.append(mean(lambda d: (number_of(d, g) - j) * (number_of(d, g) - j - 1)))
        for g, h in combinations(fam, 2):
            direct.append(mean(lambda d: (number_of(d, g) - 1) * (number_of(d, h) - 1)))
        rows = [V(r) for r in S["presence"].pos]
        multiset("presence", rows, direct)
        assert not S["presence"].eq and min(rows) > -1e-9
    # edge totals
    for r in S["edges"].eq:
        close("edge total rows", V(r), 0.0)
    for o, view in s.views.items():
        if o[1] > o[2]:
            continue
        for d in sorted({P.degree() for P in view.rows(0)}):
            base, edges, eqs = joint_edge_totals._collect(s, o, d)
            for (x, y), row in edges.items():
                want = np.zeros(7)
                ph = ev.physical(o)
                for q in ph:
                    e = sum(len(A.lists[u][q[y]]) for u in A.ctx[q[x]])
                    for u in A.ctx[q[0]]:
                        if A.degree(u, q) != d:
                            continue
                        t = 10 * p[u]
                        mb, mc = (10 * p[list(A.lists[u][q[k]])].sum() for k in (1, 2))
                        wb, wc = (10 * A.B2[q[k]][u, u] for k in (1, 2))
                        want += e * np.array([1, t, t * t, mb, mc, wb, wc]) / (len(ph) * o[0])
                for f, v in zip(row, want):
                    close("edge totals direct", V(f), v)
    if "squares" in S:
        cnt = Counter()
        light = incl = 0
        for c in (0, 1):
            for u, v in combinations(A.ctx[c], 2):
                a, b = (set(A.lists[z][1 - c]) for z in (u, v))
                k = len(a & b)
                cnt[k] += 1
                if 3 in (len(a), len(b)):
                    light += k == 2
                    incl += k == 3
        rows = [V(r) for r in S["squares"].pos]
        close("squares", rows[0], 3 * cnt[2] - cnt[3])
        close("squares", rows[1], cnt[2] + light - 3 * incl)
        sign["squares nonnegative" if min(rows) > -1e-9 else "squares NEGATIVE"] += 1
    tested = [abs(V(r)) / max(1, V.scale(r)) for r in s.eq if V.known(r)]
    cmp["all assigned model equations"] += len(tested)
    worst["all assigned model equations"] = max(worst["all assigned model equations"], max(tested))
    assert max(tested) < 1e-9
print(case, "graphs", used)
for k in cmp:
    print("  ", k, cmp[k], "largest deviation %.1e" % worst[k])
for k in sign:
    print("  ", k, sign[k])
print("seconds", round(time.time() - t0, 1))
