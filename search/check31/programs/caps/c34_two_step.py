"""C3/C4: the grouped two-step system for x (outside a ten T) with k neighbours Y in T and m = |Z|, Z = N_B(Y).
Own rules for the inner products; every row and matrix entry of the author's system is compared with own rows,
then the integer certificates are evaluated with own arithmetic (lin.evaluate)."""
import gzip, json, sys
from fractions import Fraction as Q
from lin import add, evaluate, prim
R = "../../../unequal/"
sys.dont_write_bytecode = True
sys.path.insert(0, R)
ONE = {1: 1}
# groups: 0 = {x}, 1 = A - x, 2 = Z (m events), 3 = B - Z, 4 = T - Y (10-k), 5 = Y (k)
CTX = {0: "A", 1: "A", 2: "B", 3: "B", 4: "T", 5: "T"}
FORB = {(0, 2), (0, 4), (3, 5)}      # x-Z : triangle through Y;  x-(T-Y): definition of Y;  Y-(B-Z): definition of Z

def touch(g, h):
    g, h = min(g, h), max(g, h)
    return CTX[g] != CTX[h] and (g, h) not in FORB

def own(m, k):
    size = {0: 1, 1: None, 2: m, 3: None, 4: 10 - k, 5: k}
    def P(i):
        return {("p", i): 1}
    def ip(u, v):
        """Re<R_g f_i | R_h f_j>, u=(i,g), v=(j,h), R_i f_i = f_i"""
        (i, g), (j, h) = u, v
        if g != h and not touch(g, h):
            return {}                                    # orthogonal spans
        if g == h:
            if i == g and j == g:
                return P(g)
            if i == g:                                   # <f_g|R_g f_j> = <f_g|f_j>
                a, b = g, j
                return {("f", min(a, b), max(a, b)): 1}
            if j == g:
                a, b = g, i
                return {("f", min(a, b), max(a, b)): 1}
            return {("g", min(u, v), max(u, v)): 1}
        # g, h touch, different contexts
        if i == g and j == h:
            return {("f", min(i, j), max(i, j)): 1}      # <f_i|f_j>
        if i == j and i not in (g, h) and size[i] == 1:  # single event: no triangle x - g - h
            return {}
        return {("g", min(u, v), max(u, v)): 1}
    grp = range(6)
    N = {i: [j for j in grp if touch(i, j)] for i in grp}
    nodes = [(g, g) for g in grp] + [(g, t) for g in grp for t in N[g]]
    M = [[ip(u, v) for v in nodes] for u in nodes]
    pos, eq, blocks = [], [], [M]
    for i in grp:
        if size[i]:
            pos.append(P(i)); pos.append(add((size[i], ONE), (-9, P(i))))
    for c in "ABT":
        eq.append(add(*[(1, P(i)) for i in grp if CTX[i] == c], (-1, ONE)))
    for u in nodes:
        i, g = u
        for b in N[g]:                                   # <R_g f_i|f_b> = <R_g f_i|R_g f_b>
            eq.append(add((1, ip(u, (b, b))), (-1, ip(u, (b, g)))))
        for c in "ABT":                                  # R_g psi = f_g, psi = sum of the f_b over a context
            if c != CTX[g]:
                eq.append(add((1, ip(u, (g, g))), *[(-1, ip(u, (b, g))) for b in N[g] if CTX[b] == c]))
    for i in grp:
        if size[i] is None or size[i] == 1:
            continue
        q = [i] + N[i]
        def tau(g):
            return {("tau", i, g): 1}
        B = []
        for g in q:
            row = []
            for h in q:
                if g == h == i: a = {("p", i): size[i]}
                elif g == i: a = tau(h)
                elif h == i or g == h: a = tau(g)
                else: a = {}
                row.append(add((1, a), (-1, ip((i, g), (i, h)))))
            B.append(row)
        blocks.append(B)
    # whole ten T = Y + (T-Y): |(2P+2Q-1)v|^2 <= n |v|^2 for v = f_T = psi
    U = [4, 5]
    n = 10
    X = [(i, j) for i in U for j in N[i] if CTX[j] == "A"]
    Y = [(i, j) for i in U for j in N[i] if CTX[j] == "B"]
    pos.append(add((n - 1, add(*[(1, P(i)) for i in U])), *[(-8, ip(a, b)) for a in X for b in Y]))
    return nodes, eq, pos, blocks

def translate(s):
    """author's coordinate names -> own names"""
    back = {}
    for name, j in s.ids.items():
        if name == ("moment", (), (), ()) or j == 0:
            back[j] = 1
        elif name[0] == "p":
            back[j] = ("p", name[1])
        elif name[0] == "r":
            back[j] = ("tau", name[1], name[2])
        else:
            (i, g), (l, h) = name[1:]
            if i == g and l == h:
                back[j] = ("f", min(i, l), max(i, l))
            else:
                back[j] = ("g", min(name[1:]), max(name[1:]))
    return back

def named(row, back):
    out = {}
    for j, v in row.items():
        if v:
            assert back[j] not in out
            out[back[j]] = v
    return out

def signless(f):
    f = prim(f)
    items = sorted(f.items(), key=lambda t: str(t[0]))
    if items and items[0][1] < 0:
        items = [(a, -b) for a, b in items]
    return tuple(items)

import mixed_high as mh
certs = json.load(gzip.open(R + "mixed_high.json.gz"))
want = [("charge", 5, 3), ("charge", 5, 4), ("cap", 5, 3), ("cap", 5, 4),
        ("charge", 6, 3), ("charge", 6, 4), ("charge", 6, 5), ("charge", 5, 1), ("charge", 5, 2), ("cap", 5, 1), ("cap", 5, 2)]
for kind, m, k in want:
    s, x, y = mh.grouped(m, k)
    assert dict(x) == {s.ids[("p", 0)]: 1} and dict(y) == {s.ids[("p", 5)]: 1}
    back = translate(s)
    nodes, eq, pos, blocks = own(m, k)
    oe = {signless(f) for f in eq}
    op = {tuple(sorted(prim(f).items(), key=lambda t: str(t[0]))) for f in pos}
    aeq = [named(r, back) for r in s.eq]
    apos = [named(r, back) for r in s.pos]
    miss = [f for f in aeq if signless(f) not in oe] + [f for f in apos if tuple(sorted(prim(f).items(), key=lambda t: str(t[0]))) not in op]
    ab = [[[named(f, back) for f in row] for row in B] for B in s.blocks]
    same = len(ab) == len(blocks) and all(ab[i] == blocks[i] for i in range(len(ab)))
    if kind == "charge":
        claim = add((18, {("p", 0): 1}), (6, {("p", 5): 1}), (-(m - 1), ONE)); txt = f"18X+6M<{m-1}"
    else:
        num, den = (1013, 10000) if k == 4 else (132, 1250)
        claim = add((den, {("p", 0): 1}), (-num, ONE)); txt = f"X<{num}/{den}"
    cert = certs[f"{kind}-{m}-{k}-"]
    # own rows are used wherever they agree with the author's list (order of the author's list)
    c, r = evaluate(aeq, apos + [claim], blocks if same else ab, cert)
    tot = c + 10 * sum(map(abs, r.values()))
    print(kind, m, k, "rows not among own rows:", len(miss), "blocks equal:", same, "const", c, "err", 10 * sum(map(abs, r.values())), "negative:", tot < 0, txt)
    assert not miss and same and tot < 0
# C4 without certificates
print("m>=7: 24M/(1+3M) < 6 for M < 1;  m=6, M<=5/9:", 24 * Q(5, 9) / (1 + 3 * Q(5, 9)), " m=5, M<=1/3:", 24 * Q(1, 3) / (1 + 3 * Q(1, 3)))
