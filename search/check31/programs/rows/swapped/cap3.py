"""Exact check of p <= 71/640 for an event with exactly three neighbours in another context, own assembly of the Gram matrix.

Vectors: psi, a_1..a_3 (the neighbours of r in A), r in C, B_m and C_m (m = 1..7: sums over the events of B, of C without r,
whose neighbours among a_1..a_3 are exactly m).  All entries are real parts.  Data: factors L and multipliers of rowcaps.json.gz.
"""
import gzip
import json
from fractions import Fraction

R = "../../../../unequal/rowcaps.json.gz"
cert = json.loads(gzip.decompress(open(R, "rb").read()))["cubic"]
names = ["psi", "a1", "a2", "a3", "r"] + [f"B{m}" for m in range(1, 8)] + [f"C{m}" for m in range(1, 8)]


def kind(v):
    return v[0]


def mask(v):
    return 1 << (int(v[1]) - 1) if v[0] == "a" else 7 if v == "r" else int(v[1])


def entry(u, v):
    """Linear form: dict of variables (string) -> coefficient."""
    if u == v or v == "psi" or u == "psi":
        x = v if u == "psi" else u
        return {"1": 1} if x == "psi" else {"|" + x + "|": 1}
    ctx = {"a": "A", "r": "C", "B": "B", "C": "C"}
    cu, cv = ctx[kind(u)], ctx[kind(v)]
    if cu == cv:
        return {}
    if "A" in (cu, cv):
        if not mask(u) & mask(v):  # a_i is no neighbour of these events
            return {}
    elif mask(u) & mask(v):  # b and c have a common neighbour, hence no edge
        return {}
    a, b = sorted((u, v), key=names.index)
    return {a + "." + b: 1}


# equations, in the order: for each a: B side, C side; then r
eqs = []
for a in ("a1", "a2", "a3"):
    for side in ([f"B{m}" for m in range(1, 8)], ["r"] + [f"C{m}" for m in range(1, 8)]):
        row = {"|" + a + "|": 1}
        for x in side:
            for k, c in entry(a, x).items():
                row[k] = row.get(k, 0) - c
        eqs.append(row)
row = {"|r|": 1}
for a in ("a1", "a2", "a3"):
    for k, c in entry("r", a).items():
        row[k] = row.get(k, 0) - c
eqs.append(row)
pos = [{"|r|": 640, "1": -71}]  # negation of the claim
assert len(eqs) == len(cert["equalities"]) and len(pos) == len(cert["nonnegative"]) == 1 and cert["nonnegative"][0] > 0
tot = {}


def add(form, w):
    for k, c in form.items():
        tot[k] = tot.get(k, 0) + w * c


for w, e in zip(cert["equalities"], eqs):
    add(e, w)
for w, e in zip(cert["nonnegative"], pos):
    add(e, w)
(L,) = cert["factors"]
assert len(L) == len(names)
# trace of (L L^T) with the Gram matrix, L given by rows
for i in range(len(names)):
    for j in range(len(names)):
        w = sum(x * y for x, y in zip(L[i], L[j]))
        add(entry(names[i], names[j]), w)
c = tot.pop("1")
r = sum(abs(v) for v in tot.values())
print("constant", c, "sum of |other coefficients|", r, "value", float(Fraction(c + r, abs(c))))
assert c + r < 0
print("p_r >= 71/640 is impossible; cap on 10p:", Fraction(710, 640), float(Fraction(710, 640)))
