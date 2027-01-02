"""Check exclusive-neighbour upper bounds by exact arithmetic.
Uses the integer residual method of search/degree30 in ManekiMeow/threecontext.
Run with no arguments, using only the Python standard library.
"""

from pathlib import Path
import gzip
import json


class Form(dict):
    def add(self, other, factor=1):
        for i, x in other.items():
            self[i] = self.get(i, 0) + factor * x
        return self

    def __add__(self, other):
        return Form(self).add(other)

    def __sub__(self, other):
        return Form(self).add(other, -1)

    def __rmul__(self, x):
        return Form().add(self, x)


def total(forms):
    result = Form()
    for form in forms:
        result.add(form)
    return result


class System:
    def __init__(self):
        self.ids = {}
        self.eq, self.pos, self.blocks = [], [], []
        self.one = self.var("one")

    def var(self, *name):
        return Form({self.ids.setdefault(name, len(self.ids)): 1})


def residual(system, cert):
    result = Form()
    for key, rows in [("equalities", system.eq), ("nonnegative", system.pos)]:
        for w, row in zip(cert[key], rows, strict=True):
            if type(w) is not int or (key == "nonnegative" and w < 0):
                raise ValueError("bad multiplier")
            result.add(row, w)
    for lower, block in zip(cert["factors"], system.blocks, strict=True):
        if len(lower) != len(block):
            raise ValueError("wrong matrix size")
        for i, row in enumerate(lower):
            if len(row) != i + 1 or any(type(x) is not int for x in row):
                raise ValueError("bad row of Gram factor")
            for j in range(i + 1):
                if block[i][j] != block[j][i]:
                    raise ValueError("asymmetric block")
                dot = sum(x * y for x, y in zip(row, lower[j]))
                result.add(block[i][j], dot if i == j else 2 * dot)
    if system.one != {0: 1} or any(type(v) is not int for v in result.values()):
        raise ValueError("expected integer form with variable 0 fixed to one")
    constant = result.pop(0, 0)
    return constant, result


def model(k, limit=None):
    s = System()
    one = s.one
    y = ("B", 0, "y")
    b = [("B", i, "b") for i in range(k + 1)]
    c = [("C", i, "p") for i in range(1, k + 1)]
    d = [("C", i, "n") for i in range(k + 1)]
    groups = [y] + b + c + d
    base = ["S", "H", "U"]
    # vectors sums within groups, their projections of H, projections of y
    V = (
        base
        + [(g, "s") for g in groups]
        + [(g, "h") for g in b + d if g[1] > 0]
        + [(g, "y") for g in c]
    )

    def z(g):
        return (g, "s")

    def h(g):
        return z(g) if g in c else (g, "h")

    def t(g):
        return (g, "y")

    def dot(i, j):
        if V.index(i) > V.index(j):
            return dot(j, i)
        if i == "S":
            return (
                one
                if j == "S"
                else (
                    dot("H", "H")
                    if j == "H"
                    else (dot(z(y), z(y)) if j == "U" else dot(z(j[0]), j))
                )
            )
        if i == "H":
            if j == "U":
                return Form()
            if j != "H":
                g, a = j
                if g[1] == 0:
                    return Form()
                if a == "h" or g in c:
                    return dot(h(g), j)
                if a == "s":
                    return dot(j, h(g))
        elif i == "U":
            if j != "U":
                if j[0] in c:
                    return Form()
                if j == z(y):
                    return dot("U", "U")
        else:
            g, a = i
            l, f = j
            if g[0] == l[0] and g != l:
                return Form()
            if g[0] != l[0] and g[1] + l[1] > k:
                return Form()
            if g == y and l in c:
                return dot(t(l), j)
            if g == y and l in d:
                return Form()
        return s.var("v", i, j)

    s.blocks.append([[dot(i, j) for i in V] for j in V])
    W = [v for v in V if v == "H" or (v not in base and 0 < v[0][1] < k)]

    def sign(i, j):
        if i == "H" or j == "H":
            return k - (1 if i == j else (i if i != "H" else j)[0][1])
        g = i[0]
        l = j[0]
        return k * g[1] * (g == l) - g[1] * l[1]

    s.blocks.append([[sign(i, j) * dot(i, j) for i in W] for j in W])
    for i in V:
        for G in ([y] + b, c + d):
            s.eq.append(dot(i, "S") - total(dot(i, z(g)) for g in G))
    p = dot("H", "H")
    q = dot(z(y), z(y))  # The table in exclusive.md bounds 9*q.
    s.pos.extend([k * one - 9 * p, one - 9 * q])
    s.pos.append(
        (k - 1) * p - 8 * total(dot(h(g), h(l)) for g in b[1:] for l in c + d[1:])
    )
    if limit:
        s.pos.append(limit[1] * 9 * q - limit[0] * one)
    return s, list(q)[0]


LIMITS = (750, 3130, 5850, 7860, 9470, 9993)


def check():
    cert = json.loads(
        gzip.decompress(Path(__file__).with_suffix(".json.gz").read_bytes())
    )
    for k, num in enumerate(LIMITS, 1):
        scale = 1 if k == 6 else 10
        s, _ = model(k, (num // scale, 10000 // scale))
        c, r = residual(s, cert[str(k)])
        upper = c + sum(map(abs, r.values()))
        if upper >= 0:
            raise ValueError("Certificate failed")
        print("k", k, "q <", str(num) + "/10000", "verified, upper residual", upper)


if __name__ == "__main__":
    check()
