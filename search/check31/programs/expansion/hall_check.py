"""Own check of the four matrices of SHIFTED_HALL.md, by a different route than ../rows/types/check_hall.py.

Every bracket of the formal vectors psi, f_x, P_x, T_x is rewritten by the rules of the proof as a linear form in
free symbols (normal form).  Then tr(MG) and 2 s W are compared as linear forms, and the positivity of M is checked
by Sylvester with the integer Bareiss scheme.  The matrix M is only DATA: how it is read does not matter for the proof.
"""
import json, sys
from collections import defaultdict
from fractions import Fraction as Q
sys.path.insert(0, "../rows/types")
sys.argv = ["x"]
import importlib.util
src = open("../rows/types/check_hall.py").read().split("def relations")[0]
ns = {}
exec(compile(src, "read", "exec"), ns)          # only the function read(rec): order of the multipliers
FILE = "../../../unequal/shifted_hall.json"


def brackets(m, contacts):
    rows = [("r", mask) for mask in range(1, 2 ** m)] + [("z",)]
    cols = [("c", h) for h in range(m)]
    items = rows + cols

    def contact(r, h):
        """1 required, 0 absent, None unknown"""
        if r[0] == "r":
            return r[1] >> h & 1
        if h == 0:
            return 1
        if contacts == 1:
            return 0
        return 1 if h == 1 else None

    def ff(x, y):                                       # [f_x,f_y]
        if x == y:
            if x[0] == "r":                             # confinement: q = sum over the covering columns
                d = defaultdict(int)
                for h in range(m):
                    if contact(x, h):
                        d["ff", x, h] += 1
                return d
            return {("q", x): 1}
        if (x[0] == "c") == (y[0] == "c"):
            return {}
        r, c = (y, x) if x[0] == "c" else (x, y)
        return {} if contact(r, c[1]) == 0 else {("ff", r, c[1]): 1}

    def pp(x, y):                                       # [P_x,P_y]
        if x != y and (x[0] == "c") != (y[0] == "c"):
            r, c = (y, x) if x[0] == "c" else (x, y)
            if contact(r, c[1]) == 1:
                return {}
        return {("pp", *sorted((x, y))): 1}

    def tt(x, y):                                       # [T_x,T_y] on one side
        return {("tt", *sorted((x, y))): 1}

    def br(u, v):
        if v == "psi":
            u, v = v, u
        if u == "psi":
            return {"one": 1} if v == "psi" else ff(v[1], v[1])
        (k, x), (l, y) = u, v
        if (k, l) in (("P", "f"), ("T", "f"), ("T", "P")):
            (k, x), (l, y) = (l, y), (k, x)
        same = (x[0] == "c") == (y[0] == "c")
        if (k, l) == ("f", "f"):
            return ff(x, y)
        if l == "P":                                    # [f,P]=[P,P]
            return pp(x, y)
        if (k, l) == ("f", "T"):
            return tt(x, y) if same else ff(x, y)
        if (k, l) == ("T", "T"):
            # both in one side: symbol; across sides: free symbol
            return tt(x, y) if same else {("ttx", *sorted((x, y))): 1}
        assert (k, l) == ("P", "T")
        return {} if x == y else {("pt", x, y): 1}

    vec = ["psi"] + [(k, x) for x in items for k in ("f", "P", "T")]
    return rows, vec, br


def bareiss(M):
    M = [r[:] for r in M]
    n, prev, out = len(M), 1, []
    for k in range(n):
        out.append(M[k][k])
        if M[k][k] <= 0:
            return out
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a = M[k][k] * M[i][j] - M[i][k] * M[k][j]
                assert a % prev == 0
                M[i][j] = a // prev
        prev = M[k][k]
    return out


total = 0
for rec in json.load(open(FILE)):
    m, contacts, s, M = ns["read"](rec)
    rows, vec, br = brackets(m, contacts)
    assert len(vec) == len(M)
    assert all(M[i][j] == M[j][i] and type(M[i][j]) is int for i in range(len(M)) for j in range(len(M)))
    lhs = defaultdict(int)
    for i, u in enumerate(vec):
        for j, v in enumerate(vec):
            if M[i][j]:
                for k, c in br(u, v).items():
                    lhs[k] += c * M[i][j]
    # W = m[psi,psi] - (8+m) sum q_i + 8 sum_{i,j in I} [P_i,T_j]
    W = defaultdict(int)
    W["one"] += m
    for x in rows:
        for k, c in br("psi", ("f", x)).items():
            W[k] -= (8 + m) * c
        for y in rows:
            for k, c in br(("P", x), ("T", y)).items():
                W[k] += 8 * c
    diff = {k: lhs[k] - 2 * s * W[k] for k in set(lhs) | set(W) if lhs[k] != 2 * s * W[k]}
    minors = bareiss(M)
    total += len(minors)
    print("m", m, "contacts", contacts, "order", len(M), "tr(MG)-2sW terms left:", len(diff),
          "minors all positive:", len(minors) == len(M) and min(minors) > 0, "det", minors[-1])
print("minors", total)

# middle sizes, exact
def plane(m, h, b):
    k = min((m - (1 + h) * j) ** 2 / Q(m * j) for j in range(1, m + 1))
    return k, 9 * h * h + b * b / 9, 2 * h - 2 - k - 2 * b / 9, m + 1 - 6 * h - 2 * b / 9
print("m=5", plane(5, Q(1), Q(0)))
k4, a4, d4, u4 = plane(4, Q(3, 4), Q(27, 4)); k6, a6, d6, u6 = plane(6, Q(4, 3), Q(45, 4))
print("m=4", k4, a4, d4, u4, " m=6", k6, a6, d6, u6)
c0, cd, cu = 2 * a4 + a6 + 9 * d6 + 9 * u6, 2 * d4 - u6, 2 * u4 - d6
print("sum:", c0, cd, "d", cu, "u;  at d=u=3:", c0 + 3 * (cd + cu))
print("disconnected case degrees 4k/(k+3):", [(k, Q(4 * k, k + 3)) for k in (2, 3, 7, 8)])
# leaf: remaining v events have mass >= 24/25, each <= 1/9
print("m=1: v >= 9*24/25 =", Q(9 * 24, 25))
