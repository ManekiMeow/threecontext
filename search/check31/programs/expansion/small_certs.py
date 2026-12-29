"""E3 / E4: own check of one_step.json.gz (10 certificates) and far_groups.json.gz (11 certificates).

1. The rows are rebuilt here from the derivation in report.md (own code, own names).  The author's builder is used only to
   learn which multiplier belongs to which row (names of the coordinates, order of the rows); every author's equation /
   inequality / matrix entry is translated to the own names and must be one of the own rows.
2. Own integer checker: 0 <= c + sum r_i x_i <= c + K sum |r_i| < 0.
"""
import gzip, json, sys
from collections import defaultdict
from math import gcd
R = "../../../unequal"
sys.path[:0] = [R, R + "/../degree30"]
sys.dont_write_bytecode = True
import one_step, far_groups


def norm(d, eq):
    it = sorted(((k, v) for k, v in d.items() if v), key=lambda kv: repr(kv[0]))
    if not it:
        return None
    g = gcd(*(v for _, v in it))
    if eq and it[0][1] < 0:
        g = -g
    return tuple((k, v // g) for k, v in it)


def lin(*terms):
    out = defaultdict(int)
    for c, f in terms:
        for k, v in f.items():
            out[k] += c * v
    return {k: v for k, v in out.items() if v}


ONE = {"1": 1}


class Partition:
    """k marked single events and the rest of a ten; groups of B and C by exact adjacency mask to the marked events."""

    def __init__(self, k, sizeB, sizeC):
        self.k = k
        self.size = {("A", i): 1 for i in range(k)}
        self.size["A", "rest"] = 10 - k
        for X, tab in (("B", sizeB), ("C", sizeC)):
            for m in range(1 << k):
                n = tab.get(m, 0) if m else None              # mask 0: arbitrary size
                if n != 0:
                    self.size[X, m] = n
        self.G = list(self.size)
        self.nb = {g: [t for t in self.G if self.adj(g, t)] for g in self.G}

    def adj(self, g, t):
        """may there be a non-zero overlap between the spans?"""
        if g[0] == t[0]:
            return False
        if g[0] != "A" and t[0] != "A":
            return g[1] & t[1] == 0                            # a common marked neighbour forbids it (triangle)
        a, b = (g, t) if g[0] == "A" else (t, g)
        return a[1] == "rest" or bool(b[1] >> a[1] & 1)

    def ip(self, x, y):
        """Re <R_g f_i | R_t f_j>, x=(i,g), y=(j,t); (i,i) stands for f_i, which lies in the span of i"""
        (i, g), (j, t) = x, y
        if g != t:
            if not self.adj(g, t):
                return {}
            if i == j and i not in (g, t) and self.size[i] == 1:
                return {}                                     # projections of one event on disjoint groups
        else:
            if i == g and j == g:
                return {("p", g): 1}
            if i == g:
                return self.ip((g, g), (j, j))                # <f_g|R_g f_j> = <f_g|f_j>
            if j == g:
                return self.ip((i, i), (g, g))
        return {("g",) + tuple(sorted((x, y), key=repr)): 1}

    def rows(self):
        eq, pos, blocks = set(), set(), []
        ctx = {X: [g for g in self.G if g[0] == X] for X in "ABC"}
        P = lambda g: {("p", g): 1}
        for X in "ABC":
            eq.add(norm(lin((1, ONE), *((-1, P(g)) for g in ctx[X])), True))
        for g in self.G:
            if self.size[g]:
                pos.add(norm(P(g), False))
                pos.add(norm(lin((self.size[g], ONE), (-9, P(g))), False))
        nodes = [(g, g) for g in self.G] + [(g, t) for g in self.G for t in self.nb[g]]
        for x in nodes:
            g = x[1]                                          # x lies in the span of the group g
            for b in self.nb[g]:
                eq.add(norm(lin((1, self.ip(x, (b, g))), (-1, self.ip(x, (b, b)))), True))
            for X in "ABC":
                if X != g[0]:                                 # f_g = R_g psi = sum over the context X of R_g f_b
                    eq.add(norm(lin((1, self.ip(x, (g, g))), *((-1, self.ip(x, (b, g))) for b in ctx[X] if b in self.nb[g])), True))
        blocks.append((nodes, [[self.ip(x, y) for y in nodes] for x in nodes]))
        for i in self.G:
            n = self.size[i]
            if n is None or n < 2:
                continue
            q = [i] + self.nb[i]
            tau = {g: {("tau", i, g): 1} for g in self.nb[i]}
            M = []
            for g in q:
                row = []
                for t in q:
                    if g == i and t == i:
                        a = lin((n, P(i)))
                    elif g == i or g == t:
                        a = tau[t]
                    elif t == i:
                        a = tau[g]
                    else:
                        a = {}
                    row.append(lin((1, a), (-1, self.ip((i, g), (i, t)))))
                M.append(row)
            blocks.append(([(i, g) for g in q], M))
        for X in "ABC":
            known = [g for g in ctx[X] if self.size[g] is not None]
            Y, Z = [c for c in "ABC" if c != X]
            for mask in range(1, 1 << len(known)):
                U = [g for a, g in enumerate(known) if mask >> a & 1]
                if len(U) < 2:
                    continue
                n = sum(self.size[g] for g in U)
                terms = [(n - 1, P(g)) for g in U]
                for i in U:
                    for j in U:
                        for g in self.nb[i]:
                            for t in self.nb[j]:
                                if g[0] == Y and t[0] == Z:
                                    terms.append((-8, self.ip((i, g), (j, t))))
                pos.add(norm(lin(*terms), False))
        eq.discard(None); pos.discard(None)
        return eq, pos, blocks


ANY = None
CASES = {   # name: (k, B masks, C masks, extra inequality)
    "one side": (2, {1: 1, 3: ANY}, {2: ANY, 3: ANY}, (25, -4)),
    "two sides": (2, {1: 1, 3: ANY}, {2: 1, 3: ANY}, (1000, -146)),
    "chain": (3, {4: ANY, 6: 1, 7: ANY}, {1: ANY, 3: ANY, 7: ANY}, None),
    "reversed chain": (3, {4: ANY, 6: ANY, 7: ANY}, {1: 1, 3: ANY, 7: ANY}, None),
    "two supersets": (3, {2: 1, 4: 1, 7: ANY}, {1: ANY, 3: ANY, 5: ANY, 7: ANY}, None),
    "two subsets": (3, {2: ANY, 4: ANY, 6: ANY, 7: ANY}, {3: 1, 5: 1, 7: ANY}, None),
    "two supersets without singleton 1": (3, {2: 1, 4: ANY, 7: ANY}, {3: ANY, 5: ANY, 7: ANY}, None),
    "four singletons": (2, {1: 1, 2: 1, 3: ANY}, {1: 1, 2: 1, 3: ANY}, (200, -37)),
    "three deletions both sides": (3, {3: 1, 5: 1, 6: 1, 7: ANY}, {3: 1, 5: 1, 6: 1, 7: ANY}, None),
    "three deletions one side": (3, {1: 1, 2: 1, 4: 1, 7: ANY}, {3: 1, 5: 1, 6: 1, 7: ANY}, None),
}


def certify(s, cert, K):
    tot = defaultdict(int)
    assert len(cert["equalities"]) == len(s.eq) and len(cert["nonnegative"]) == len(s.pos) and len(cert["factors"]) == len(s.blocks)
    for w, row in zip(cert["equalities"], s.eq):
        assert type(w) is int
        for k, v in row.items():
            tot[k] += w * v
    for w, row in zip(cert["nonnegative"], s.pos):
        assert type(w) is int and w >= 0
        for k, v in row.items():
            tot[k] += w * v
    for L, B in zip(cert["factors"], s.blocks):
        n = len(B)
        assert len(L) == n and all(len(L[i]) == i + 1 for i in range(n)) and all(type(v) is int for r in L for v in r)
        for i in range(n):
            for j in range(n):
                w = sum(a * b for a, b in zip(L[i], L[j]))       # (L L^T)_ij
                for k, v in B[i][j].items():
                    tot[k] += w * v
    c = tot.pop(0)
    err = K * sum(abs(v) for v in tot.values())
    return c, err


def compare(name, s, eq, pos, blocks, tr):
    """translate the author's rows by tr and look them up"""
    T = lambda f: lin(*((v, tr(k)) for k, v in f.items() if v))
    miss = [0, 0, 0]
    for row in s.eq:
        q = norm(T(row), True)
        miss[0] += q is not None and q not in eq
    for row in s.pos:
        q = norm(T(row), False)
        miss[1] += q is not None and q not in pos
    assert len(blocks) == len(s.blocks), (len(blocks), len(s.blocks))
    for (nodes, M), (perm, B) in zip(blocks, s.blocks):
        ix = {x: i for i, x in enumerate(nodes)}
        assert len(perm) == len(nodes) == len(B)
        for a, x in enumerate(perm):
            for b, y in enumerate(perm):
                miss[2] += lin((1, T(B[a][b])), (-1, M[ix[x]][ix[y]])) != {}
    return miss


print("== ONE_STEP")
data = json.load(gzip.open(R + "/one_step.json.gz"))
cs = list(one_step.cases())
assert len(cs) == len(data) == len(CASES)
for (name, s), cert in zip(cs, data):
    k, SB, SC, extra = CASES[name]
    P = Partition(k, SB, SC)
    eq, pos, blocks = P.rows()
    if extra:
        a, b = extra
        pos.add(norm(lin((b, ONE), *((a, {("p", ("A", i)): 1}) for i in range(2))), False))
    # the author's group numbers -> own names
    num = {i: ("A", i) for i in range(k)}
    num[k] = ("A", "rest")
    for m in range(1 << k):
        num[k + 1 + m] = ("B", m)
        num[k + 1 + (1 << k) + m] = ("C", m)
    back = {v: n for n, v in s.ids.items()}

    def tr(j):
        if j == 0:
            return ONE
        n = back[j]
        if n[0] == "p":
            return {("p", num[n[1]]): 1}
        if n[0] == "r":
            return {("tau", num[n[1]], num[n[2]]): 1}
        (i, g), (h, t) = n[1:]
        return P.ip((num[i], num[g]), (num[h], num[t]))

    groups = [g for g in range(len(num)) if num[g] in P.size]
    A_adj = {g: [t for t in groups if P.adj(num[g], num[t])] for g in groups}
    perm0 = [(num[g], num[g]) for g in groups] + [(num[g], num[t]) for g in groups for t in A_adj[g]]
    s.blocks[0:1] = [(perm0, s.blocks[0])]
    big = [g for g in groups if P.size[num[g]] and P.size[num[g]] > 1]
    for a, g in enumerate(big, 1):
        s.blocks[a:a + 1] = [([(num[g], num[g])] + [(num[g], num[t]) for t in A_adj[g]], s.blocks[a])]
    miss = compare(name, s, eq, pos, blocks, tr)
    s.blocks = [b for _, b in s.blocks]
    c, err = certify(s, cert, 10)
    print(f"{name:36s} rows not in own list (eq,pos,entries) {miss}  eq {len(s.eq)} pos {len(s.pos)} blocks {[len(b) for b in s.blocks]}"
          f"  const {c:.3e} err {err:.3e} ok {c + err < 0}", flush=True)

print("== FAR_GROUPS")
data = json.load(gzip.open(R + "/far_groups.json.gz"))
V = ["psi", "x", "U", "S", "T", "Bx", "Cx", "BU", "CU", "AS", "CS", "AT", "BT"]
span = dict(psi="ABC", x="A", U="A", S="B", T="C", Bx="B", Cx="C", BU="B", CU="C", AS="A", CS="C", AT="A", BT="B")


def far_ip(u, v):
    """normal form of the 13x13 Gram matrix, from the derivation"""
    if V.index(u) > V.index(v):
        u, v = v, u
    if u == v == "psi":
        return ONE
    base = {"Bx": "x", "Cx": "x", "BU": "U", "CU": "U", "AS": "S", "CS": "S", "AT": "T", "BT": "T"}
    if u == "psi":                                    # <psi|P f> = <psi|f> = |f|^2
        w = base.get(v, v)
        return {(w, w): 1}
    # a projected vector against a vector of the target span: drop the projection
    if v in base and span[v] in span[u]:
        # <u|P_Z w> = <u|w> for u in span Z
        w = base[v]
        if u in base and base[u] != u and span[u] == span[v]:
            pass                                      # both projected into the same span: keep symbol P_Zw . P_Zw' (see below)
        else:
            return far_ip(u, w)
    if u in base and span[u] in span[v]:
        if not (v in base):
            return far_ip(base[u], v)
    # <u|P_Z w> = <P_Z u|P_Z w>, when P_Z u is one of the thirteen vectors
    for s_, t_ in ((u, v), (v, u)):
        if t_ in base and s_ not in base:
            for q in base:
                if base[q] == s_ and span[q] == span[t_]:
                    return far_ip(q, t_)
    zero = [("x", "U"), ("U", "S"), ("U", "T"), ("S", "T"), ("Bx", "Cx"), ("Bx", "BU"), ("Cx", "CU"), ("Bx", "BT"), ("Cx", "CS"),
            ("S", "Cx"), ("T", "Bx"), ("U", "AS"), ("U", "AT")]
    if (u, v) in zero or (v, u) in zero:
        return {}
    if (u, v) in (("x", "S"), ("x", "T")):
        return {("x", "x"): 1}
    return {(u, v): 1}


for (name, s), cert in zip(far_groups.cases(), data, strict=True):
    back = {v: n for n, v in s.ids.items()}
    tr = lambda j: ONE if j == 0 else far_ip(V[back[j][0]], V[back[j][1]])
    T = lambda f: lin(*((v, tr(k)) for k, v in f.items() if v))
    bad_eq = [r for r in s.eq if T(r)]
    kind, h, bound = name
    if kind == "five":
        h = 5
    p, u = {("x", "x"): 1}, {("U", "U"): 1}
    S2, T2 = {("S", "S"): 1}, {("T", "T"): 1}
    ip = far_ip
    want = set()
    add = lambda *t: want.add(norm(lin(*t), False))
    add((1, p)); add((1, ONE), (-9, p)); add((1, u)); add((h, ONE), (-9, u))
    add((9 - h, ONE), (-9, ONE), (9, p), (9, u))
    if h > 1 or ip("BU", "CU"):
        add((h - 1, u), (-8, ip("BU", "CU")))
    # rest of the ten: v = psi - x - U, n = 9-h
    cross = [(1, ONE), (-1, ip("psi", "Cx")), (-1, ip("psi", "CU")), (-1, ip("psi", "Bx")), (-1, ip("psi", "BU"))]
    cross += [(1, ip(a, b)) for a in ("Bx", "BU") for b in ("Cx", "CU")]
    add((8 - h, ONE), (-(8 - h), p), (-(8 - h), u), *((-8 * c, f) for c, f in cross))

    def comp(n, X2, a, b):                               # complement of S (or T): n events, v = psi - S
        add((n, ONE), (-9, ONE), (9, X2))
        add((n - 1, ONE), (-(n - 1), X2), (-8, ONE), (8, ip("psi", a)), (8, ip("psi", b)), (-8, ip(a, b)))
    if kind == "mass":
        add((100, S2), (-bound, ONE))
    elif kind == "tight":
        comp(h + 2, S2, "AS", "CS"); add((bound, p), (-1, ONE))
    else:
        comp(7, S2, "AS", "CS"); comp(8, T2, "AT", "BT")
    bad_pos = [r for r in s.pos if norm(T(r), False) not in want]
    B = s.blocks[0]
    bad_ent = sum(T(B[i][j]) != far_ip(V[i], V[j]) for i in range(13) for j in range(13))
    c, err = certify(s, cert, 1)
    print(name, "eq not identically true:", len(bad_eq), " pos not in own list:", len(bad_pos), " entries differing:", bad_ent,
          f" const {c:.3e} err {err:.3e} ok {c + err < 0}", flush=True)
