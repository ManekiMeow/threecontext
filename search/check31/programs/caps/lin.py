"""Own minimal linear forms and certificate evaluation (integers only)."""
from collections import defaultdict

class Var:
    """Names -> linear forms {name: int}. The constant has the name 1."""

def lf(**k):
    return dict(k)

def add(*terms):
    """add((coef, form), ...)"""
    out = defaultdict(int)
    for c, f in terms:
        for k, v in f.items():
            out[k] += c * v
    return {k: v for k, v in out.items() if v}

def prim(f):
    from math import gcd
    g = 0
    for v in f.values():
        g = gcd(g, v)
    return {k: v // g for k, v in f.items()} if g else {}

def evaluate(eqs, poss, blocks, cert):
    """sum of (free integer)*(eq) + (nonnegative integer)*(pos) + <L L^T, block>"""
    out = defaultdict(int)
    assert len(eqs) == len(cert["equalities"]), (len(eqs), len(cert["equalities"]))
    assert len(poss) == len(cert["nonnegative"]), (len(poss), len(cert["nonnegative"]))
    assert len(blocks) == len(cert["factors"])
    for w, row in zip(cert["equalities"], eqs):
        assert type(w) is int
        for k, v in row.items():
            out[k] += w * v
    for w, row in zip(cert["nonnegative"], poss):
        assert type(w) is int and w >= 0
        for k, v in row.items():
            out[k] += w * v
    for L, B in zip(cert["factors"], blocks):
        n = len(B)
        assert len(L) == n and all(len(L[i]) == i + 1 for i in range(n))
        for i in range(n):
            for j in range(n):
                assert B[i][j] == B[j][i]
                m = min(i, j)
                s = sum(L[i][k] * L[j][k] for k in range(m + 1))
                if s:
                    for k, v in B[i][j].items():
                        out[k] += s * v
    c = out.pop(1, 0)
    return c, {k: v for k, v in out.items() if v}
