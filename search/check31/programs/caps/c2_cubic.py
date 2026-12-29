"""C2: an event c with exactly three neighbours a1,a2,a3 in one context A has p_c < 71/640.
Own construction of the local system and own evaluation of the integer certificate 'cubic'."""
import gzip, json, sys
from lin import add, evaluate
R = "../../../unequal/"
cert = json.loads(gzip.open(R + "rowcaps.json.gz").read())["cubic"]

# vectors: psi; f_a (a=0,1,2); f_c; B_m = sum of f_b over b in B with N_A(b) cap {a1,a2,a3} = m (m=1..7);
#          C_m = the same for the events of C other than c.
ONE = {1: 1}
vecs = ["psi"] + [("a", i) for i in range(3)] + ["c"] + [("B", m) for m in range(1, 8)] + [("C", m) for m in range(1, 8)]

def ctx(v):
    return {"a": "A", "B": "B", "C": "C", "c": "C"}[v[0]]

def mask(v):
    return 7 if v == "c" else (1 << v[1]) if v[0] == "a" else v[1]

def ip(u, v):
    """Re <u|v> as a linear form in free unknowns"""
    if u == "psi" and v == "psi":
        return ONE
    if u == "psi" or v == "psi" or u == v:       # <psi|f_S> = |f_S|^2
        w = v if u == "psi" else u
        return {("m", w): 1}
    if ctx(u) == ctx(v):                         # different (disjoint) parts of one context
        return {}
    meet = mask(u) & mask(v)
    if "A" in (ctx(u), ctx(v)):
        if not meet:                             # column not adjacent to any event of the cell
            return {}
    elif meet:                                   # b ~ a ~ c' : b, c' not adjacent (no triangle)
        return {}
    k = tuple(sorted((u, v), key=vecs.index))
    return {("ip", *k): 1}

G = [[ip(u, v) for v in vecs] for u in vecs]
eq = []
A = [("a", i) for i in range(3)]
Bs = [("B", m) for m in range(1, 8)]
Cs = ["c"] + [("C", m) for m in range(1, 8)]
for a in A:
    for part in (Bs, Cs):                        # |f_a|^2 = <f_a|psi> = sum over the cells of the context
        eq.append(add((1, ip("psi", a)), *[(-1, ip(a, v)) for v in part]))
eq.append(add((1, ip("psi", "c")), *[(-1, ip("c", a)) for a in A]))   # N_A(c) = {a1,a2,a3}
pos = [add((640, ip("psi", "c")), (-71, ONE))]    # negation of the claim
c, r = evaluate(eq, pos, [G], cert)
print("order of the Gram matrix", len(vecs), "unknowns", len({k for row in G for f in row for k in f if k != 1}))
print("constant", c, " sum |coeff|", sum(map(abs, r.values())), " total", c + sum(map(abs, r.values())))
print("multiplier of the negated claim", cert["nonnegative"])
assert c + sum(map(abs, r.values())) < 0
# hence for a true configuration: 0 <= mult*(640 p - 71) + (squares) <= const + sum|coeff| < 0.  Quantitative form:
from fractions import Fraction as Q
mu = cert["nonnegative"][0]
# without the negated claim the constant is c + 71*mu; for every configuration 640 p mu >= ... gives p <= ...
print("so p_c <= 71/640 -", float(Q(-(c + sum(map(abs, r.values()))), 640 * mu)))
