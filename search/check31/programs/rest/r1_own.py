"""R1: own certificates for the local facts behind joint_squares.py.

Everything is formulated with abstract vectors: psi, the group sums f_g and the full projections P_Y f_g onto the
other contexts.  My own list of valid relations (derived in report.md):
  E1 the group sums of a context (and their projections) add up to psi
  E2 <f_g,f_h>=0 in one context, <f_g,f_g>=<f_g,psi>=<P f_g,psi>
  E3 <P_Y u,P_Y v>=<u,P_Y v>, <P_Y f_g,f_h>=<f_g,f_h> for h in Y
  E4 no contact g-h: <f_g,f_h>=0;  complete contact g-h: <P_Z f_g,P_Z f_h>=0 in the third context
  E5 singleton: <P_Y f,P_Z f>=0
  P1 9|f_g|^2 <= n|psi|^2     P2 8<P_Y v,P_Z v> <= (n-1)|v|^2 for the sum v over n events
A test is excluded by integers y (free), z>=0 with  M = sum y_k E_k - sum z_k P_k  positive definite:
then 0 < tr(M Gram) = - sum z_k P_k(Gram) <= 0.
No file of the audited branch is used.
"""
import json, sys, time
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, permutations
import numpy as np
from scipy import linalg, sparse
import clarabel


class System:
    """contexts: list of 3 lists of groups (name, size or None, mask).  marks: number of singletons in context 0."""

    def __init__(self, ctx, contact, full):
        self.ctx = ctx
        self.names = [(k, g) for k in range(3) for g in range(len(ctx[k]))]
        self.idx = {("psi",): 0}
        for k, g in self.names:
            for w in ("f",) + tuple(y for y in range(3) if y != k):
                self.idx[(k, g, w)] = len(self.idx)
        self.n = len(self.idx)
        self.E, self.P = [], []
        self.contact, self.full = contact, full
        self.relations()

    def v(self, *name):
        out = [0] * self.n
        out[self.idx[name]] = 1
        return out

    def col(self, k, g, w):
        """P_w f_(k,g); w='f' or w=k is f itself."""
        return self.v(k, g, "f" if w in ("f", k) else w)

    def form(self, u, v, c=1):
        """2c<u,v> as an integer symmetric matrix"""
        return [[c * (a * d + b * e) for d, e in zip(v, u)] for a, b in zip(u, v)]

    @staticmethod
    def add(*ms):
        return [[sum(x) for x in zip(*rows)] for rows in zip(*ms)]

    def relations(self):
        psi = self.v("psi")
        F = self.form
        for k in range(3):
            groups = range(len(self.ctx[k]))
            if not groups:
                continue
            for w in range(3):
                r = [a - sum(b) for a, *b in zip(psi, *(self.col(k, g, w) for g in groups))]
                for u in self.idx:                      # psi - sum is the zero vector: every product vanishes
                    self.E.append(F(r, self.v(*u)))
            for g in groups:
                f = self.col(k, g, "f")
                self.E.append(self.add(F(f, f), F(f, psi, -1)))
                for w in range(3):
                    if w != k:
                        self.E.append(self.add(F(f, psi), F(self.col(k, g, w), psi, -1)))
                size = self.ctx[k][g][1]
                if size is not None:
                    self.P.append(self.add(F(psi, psi, size), F(f, f, -9)))
                if size == 1:
                    y, z = [w for w in range(3) if w != k]
                    self.E.append(F(self.col(k, g, y), self.col(k, g, z)))
            for g, h in combinations(groups, 2):
                self.E.append(F(self.col(k, g, "f"), self.col(k, h, "f")))
            known = [g for g in groups if self.ctx[k][g][1] is not None]
            y, z = [w for w in range(3) if w != k]
            for m in range(1, len(known) + 1):
                for S in combinations(known, m):
                    n = sum(self.ctx[k][g][1] for g in S)
                    if n == 1:
                        continue
                    a, b, c = ([sum(t) for t in zip(*(self.col(k, g, w) for g in S))] for w in ("f", y, z))
                    self.P.append(self.add(F(a, a, n - 1), F(b, c, -8)))
        for (k, g) in self.names:
            for (l, h) in self.names:
                f, e = self.col(k, g, "f"), self.col(l, h, "f")
                for w in range(3):
                    if w not in (k, l) and (k, g) <= (l, h):
                        self.E.append(self.add(F(self.col(k, g, w), self.col(l, h, w)), F(f, self.col(l, h, w), -1)))
                        self.E.append(self.add(F(self.col(k, g, w), self.col(l, h, w)), F(self.col(k, g, w), e, -1)))
                    if w == l and k != l:               # f_h lies in context l
                        self.E.append(self.add(F(self.col(k, g, w), e), F(f, e, -1)))
                if k < l:
                    a, b = self.ctx[k][g], self.ctx[l][h]
                    if not self.contact(k, a, l, b):
                        self.E.append(F(f, e))
                    if self.full(k, a, l, b):
                        w = 3 - k - l
                        self.E.append(F(self.col(k, g, w), self.col(l, h, w)))


def definite(M):
    """Exact positive definiteness of an integer matrix by fraction-free elimination."""
    M = [list(r) for r in M]
    n = len(M)
    assert all(M[i][j] == M[j][i] for i in range(n) for j in range(n))
    last = 1
    for k in range(n):
        p = M[k][k]
        if p <= 0:
            return False
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                q, r = divmod(M[i][j] * p - M[i][k] * M[k][j], last)
                assert not r
                M[i][j] = q
        last = p
    return True


def combine(E, P, y, z):
    n = len(E[0]) if E else len(P[0])
    M = [[0] * n for _ in range(n)]
    for c, A in list(zip(y, E)) + [(-c, A) for c, A in zip(z, P)]:
        if c:
            for i in range(n):
                for j in range(n):
                    M[i][j] += c * A[i][j]
    return M


def prove(E, P, verbose=False):
    n = len((E or P)[0])
    jj, ii = np.tril_indices(n)
    w = np.where(ii == jj, 1.0, 2 ** 0.5)
    row = lambda A: np.array(A, float)[ii, jj] * w
    AE = np.array([row(A) for A in E]).T
    AP = np.array([row(A) for A in P]).T
    # independent equations
    _, r, p = linalg.qr(AE, mode="economic", pivoting=True)
    d = np.abs(np.diag(r))
    keep = sorted(p[: int((d > 1e-9 * d[0]).sum())])
    AE = AE[:, keep]
    m1, m2 = AE.shape[1], AP.shape[1]
    # variables y, z, and M(y,z) - I >= 0; minimise sum z + small quadratic regularisation
    A = sparse.vstack([sparse.hstack([sparse.csc_matrix((m2, m1)), -sparse.eye(m2)]),
                       sparse.csc_matrix(np.hstack([-AE, AP]))], format="csc")
    b = np.concatenate([np.zeros(m2), -(ii == jj).astype(float)])
    cfg = clarabel.DefaultSettings()
    cfg.verbose = False
    cfg.max_threads = 1
    H = sparse.csc_matrix(sparse.eye(m1 + m2) * 1e-6)
    c = np.concatenate([np.zeros(m1), np.ones(m2) * 1e-3])
    res = clarabel.DefaultSolver(H, c, A, b, [clarabel.NonnegativeConeT(m2), clarabel.PSDTriangleConeT(n)], cfg).solve()
    if verbose:
        print("   status", res.status, "order", n, "equations", m1, "inequalities", m2)
    if "Solved" not in str(res.status):
        return None
    x = np.array(res.x)
    for scale in (10 ** 2, 10 ** 3, 10 ** 5, 10 ** 7, 10 ** 9):
        y = [0] * len(E)
        for k, v in zip(keep, x[:m1]):
            y[k] = int(round(v * scale))
        z = [max(0, int(round(v * scale))) for v in x[m1:]]
        if definite(combine(E, P, y, z)):
            return scale, y, z
    return None


# --------------------------------------------------------------------------------------------- the 3 x 3 block
def block(counts, heavy):
    """marked rows 0,1,2 of A; counts[m] columns of B with exact mask m; the third context is one group of free size."""
    A = [("x%d" % i, 1, 1 << i) for i in range(3)] + [("rest", 7, None)]
    B = [("b%d" % m, n, m) for m, n in enumerate(counts) if n]
    C = [("all", None, None)]

    def contact(k, a, l, b):
        return not (k == 0 and l == 1 and a[2] is not None and not a[2] & b[2])

    def full(k, a, l, b):
        return k == 0 and l == 1 and a[2] is not None and bool(a[2] & b[2])

    s = System([A, B, C], contact, full)
    if heavy:
        psi = s.v("psi")
        X = [sum(t) for t in zip(*(s.v(0, i, "f") for i in range(3)))]
        Y = s.v(1, len(B) - 1, "f")
        s.P.append(s.add(s.form(psi, X), s.form(psi, Y, -1)))
    return s


# ----------------------------------------------------------------------------------------- one-step inclusions
def rows_system(k, left, right, extra=None):
    """k marked rows in a ten, the rest of 10-k rows; masks -> None (free size, possibly zero) or the exact number."""
    A = [("x%d" % i, 1, 1 << i) for i in range(k)] + [("rest", 10 - k, None)]
    B = [("b%d" % m, n, m) for m, n in left.items()]
    C = [("c%d" % m, n, m) for m, n in right.items()]

    def contact(p, a, q, b):
        if p == 0:
            return a[2] is None or bool(a[2] & b[2])
        return not a[2] & b[2]                      # common marked neighbour forbids an edge

    def full(p, a, q, b):
        return p == 0 and a[2] is not None and bool(a[2] & b[2])

    s = System([A, B, C], contact, full)
    if extra:
        psi = s.v("psi")
        num, den, rows = extra                       # assume sum of the masses of `rows` at least num/den
        s.P.append(s.add(*(s.form(s.v(0, i, "f"), s.v(0, i, "f"), den) for i in rows), s.form(psi, psi, -num)))
    return s


if __name__ == "__main__":
    out = {}
    t = time.time()
    # all profiles of a complete 3x3 block whose three rows have at most four neighbours and distinct lists
    prof = set()
    for masks in combinations_with_replacement(range(8), 7):
        if 7 in masks:
            continue                                 # a fourth common column would make the three lists of size four equal
        if any(3 + sum(m >> i & 1 for m in masks) > 4 for i in range(3)):
            continue
        if any(all((m >> i & 1) == (m >> j & 1) for m in masks) for i, j in combinations(range(3), 2)):
            continue
        n = [masks.count(i) for i in range(7)] + [3]
        prof.add(max(tuple(n[sum(1 << q[j] for j in range(3) if h >> j & 1)] for h in range(8)) for q in permutations(range(3))))
    print("profiles of a 3x3 block with rows of degree at most four and distinct lists:", sorted(prof), flush=True)
    for n in sorted(prof):
        for heavy in (False, True):
            s = block(n, heavy)
            cert = prove(s.E, s.P, True)
            print("  block", n, "mass order used:", heavy, "->", "EXCLUDED, scale %d" % cert[0] if cert else "no certificate", round(time.time() - t, 1), flush=True)
            if cert:
                out["block", n] = cert
                break
    x = None
    tests = {
        "one side, mass >= 4/25": (2, {0: x, 2: 1, 3: x}, {0: x, 1: x, 3: x}, (4, 25, (0, 1))),
        "two supersets": (3, {0: x, 2: 1, 4: 1, 7: x}, {0: x, 1: x, 3: x, 5: x, 7: x}, None),
        "two subsets": (3, {0: x, 3: 1, 5: 1, 7: x}, {0: x, 2: x, 4: x, 6: x, 7: x}, None),
    }
    for name, (k, left, right, extra) in tests.items():
        s = rows_system(k, left, right, extra)
        cert = prove(s.E, s.P, True)
        print("  test", name, "->", "EXCLUDED, scale %d" % cert[0] if cert else "no certificate", round(time.time() - t, 1), flush=True)
        if cert:
            out[name] = cert
    json.dump({str(k): v for k, v in out.items()}, open("r1_own_cert.json", "w"))
