"""Generate and check exact separators for linear subcubic pair profiles.

Requires NumPy and SciPy. Floating point is used to find the separators.
All coefficients of the inequalities and the final Farkas check are integers.
No incidence matrices are generated.
"""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

K = 10**6                     # denominator for the reflection tests
W = 20*K*K
DUAL = 10**9                  # denominator for LP multipliers


class System:
    def __init__(self):
        # Rows are (label, coefficients, bound, scaling) representing A x <= b
        # or A x = b. Scaling only affects the floating optimization.
        self.eq, self.le = defaultdict(Counter), defaultdict(Counter)
        self.rhs = Counter()
        self.cost = []        # integer, scaled by 20

    def var(self, cost=0):
        self.cost.append(cost)
        return len(self.cost)-1

    def scale(self, label):
        return W if label[0] == "test" else 1

    def matrix(self, rows):
        entries = [(i, j, v/self.scale(k)) for i, (k, row) in enumerate(rows.items())
                   for j, v in row.items() if v]
        I, J, V = zip(*entries)
        A = coo_matrix((V, (I, J)), shape=(len(rows), len(self.cost))).tocsr()
        return A, [self.rhs[k]/self.scale(k) for k in rows]

    def solve(self):
        ae, be = self.matrix(self.eq)
        au, bu = self.matrix(self.le)
        res = linprog(np.array(self.cost)/20, A_ub=au, b_ub=bu,
                      A_eq=ae, b_eq=be, bounds=(0, None), method="highs")
        if not res.success:
            raise RuntimeError(res.message)
        return res

    def check(self, res, mass_bound=150):
        # For a feasible nonnegative vector x, sum x <= 10+100+39 < 150.
        # For a <= row take a nonpositive multiplier. All integer work.
        den = DUAL*W
        slack = [w*(den//20) for w in self.cost]
        value = 0
        for rows, y, is_le in [(self.eq, res.eqlin.marginals, False),
                               (self.le, res.ineqlin.marginals, True)]:
            for (k, row), weight in zip(rows.items(), y):
                m = round(float(weight)*DUAL)
                if is_le:
                    m = min(m, 0)
                m *= W//self.scale(k)
                value += m*self.rhs[k]
                for j, v in row.items():
                    slack[j] -= m*v
        value += mass_bound*min(0, min(slack))
        if not all(type(v) is int for v in [value, *slack]):
            raise TypeError("integer certificate required")
        return value, den


def types(D):
    # x=1 means degree two, h is the number of degree-two neighbours,
    # a counts degree-two rows disjoint from the root.
    for x in (0, 1):
        for h in range(min(D, 3-x)+1):
            k = 2*(3-x)-h
            for a in range(max(0, D-x-k), min(9-k, D-x)+1):
                # Groups are (degree deficit, common columns with root, size).
                groups = [(x, -1, 1), (0, 0, 9-k-a), (1, 0, a),
                          (0, 1, k-(D-x-a)), (1, 1, D-x-a)]
                yield (x, h, a), [g for g in groups if g[2]]


def columns(groups):
    for r in (2, 3):
        for indices in combinations_with_replacement(range(len(groups)), r):
            c = tuple(indices.count(i) for i in range(len(groups)))
            if any(j > size or (j and c[0] and g == 0)
                   for j, (_, g, size) in zip(c, groups)):
                continue
            yield r, c


def problem(D, H):
    lp = System()
    E, L = lp.eq, lp.le
    lp.rhs.update(n=10, x=D, h=2*D, mark=1)
    profiles = {}
    for t, groups in types(D):
        x, h, a = t
        d = 3-x
        for mark in (0, 1):
            k = (t, mark)
            n = lp.var(-(54+8*d+4*h-D)*(1-mark))
            E["n"][n], E["x"][n], E["h"][n], E["mark"][n] = 1, x, h, mark
            # A degree-two row has u >= 1/15.
            L["cap", t][n] = x-15*mark
            if H is not None:
                E["cross"][n] = x*h
                lp.rhs["cross"] = H
                E["local cross", k][n] = -H
            else:
                L["connected"][n] = x*h
                lp.rhs["connected"] = 2*D-1
            E["columns", k][n], E["small", k][n] = -10, -D
            E["small incident", k][n] = -h
            for i, (xi, gi, mi) in enumerate(groups):
                E["degree", k, i][n] = -mi*(3-xi)
                if gi == 1:
                    E["shared", k, i][n] = -mi
                for j, (_, _, mj) in enumerate(groups):
                    if j >= i:
                        L["linear", k, i, j][n] = -mi*(mj-(i == j))
            cols = {}
            for r, c in columns(groups):
                s = sum(xi*v for (xi, _, _), v in zip(groups, c))
                j = lp.var()
                cols[j] = c
                E["columns", k][j], E["small", k][j] = 1, 3-r
                E["small incident", k][j] = (3-r)*c[0]
                if H is not None:
                    E["local cross", k][j] = (3-r)*s
                for i, (_, gi, _) in enumerate(groups):
                    E["degree", k, i][j] = c[i]
                    if gi == 1:
                        E["shared", k, i][j] = c[i]*c[0]
                    for l in range(i, len(groups)):
                        L["linear", k, i, l][j] = c[i]*(c[l]-(i == l))
                # Column ranks and numbers of small neighbours match the
                # corresponding row statistics after averaging orientations.
                E["incidence", r, s][j] = 10*c[0]-r
                E["low incidence", r, s][j] = 10*c[0]*x-s
                E["transpose", 3-r, s][j] = 1
            E["transpose", x, h][n] = -10
            # Re-root ordered pairs and triples of distinct rows.
            for i, (xi, gi, mi) in enumerate(groups[1:], 1):
                E["pair", x, xi, gi][n] += mi
                E["pair", xi, x, gi][n] -= mi
                for j, (xj, gj, mj) in enumerate(groups[1:], 1):
                    for gij in (0, 1):
                        key = ("tri", x, xi, xj, gi, gj, gij)
                        rev = ("tri", xi, x, xj, gi, gij, gj)
                        if key == rev:
                            continue
                        if not gij:
                            count = mi*(mj-(i == j))
                            E[key][n] += count
                            E[rev][n] -= count
                        for z, c in cols.items():
                            q = (2*gij-1)*c[i]*(c[j]-(i == j))
                            if q:
                                E[key][z] += q
                                E[rev][z] -= q
            if not mark:
                profiles[t] = n, lp.var(20), groups, cols
    return lp, profiles


def test(row, D, t, data, alpha, z, bc):
    """Add the score lower bound with coefficients rounded to multiples of 1/K."""
    x, h, _ = t
    n, v, groups, cols = data
    a, b, c, *z = [round(K*float(q)) for q in (alpha, *bc, *z)]
    S = b*D+c*h+sum(zi*(3-xi)*mi for zi, (xi, _, mi) in zip(z, groups))
    norm = sum(mi*(zi-a*(i == 0))**2 for i, (zi, (_, _, mi)) in enumerate(zip(z, groups)))
    row[n] = (4*K*(a*(13-x)+b*D+c*h+10*(c-b)*x) - 20*norm + S*S)
    row[v] = -W
    for j, col in cols.items():
        w = sum(zi*l for zi, l in zip(z, col)) + (3-sum(col))*(b+c*col[0])
        row[j] = -10*w*w


def generate(lp, profiles, D, it, sol=None):
    """Suggest tests from conditional quadratic minima. Not used in verification."""
    H, L = np.zeros((2, 2)), np.zeros(2)
    responses = {}
    for t, data in profiles.items():
        n, v, groups, cols = data
        x, h, _ = t
        if sol is None or sol[n] < 1e-8:
            z = [(5 if g == -1 else int(g == 0))/3+1/30 for _, g, _ in groups]
            responses[t] = 3, z
            if sol is None:
                test(lp.le["test", it, t], D, t, data, 3, z, (0, 0))
            continue
        mass = np.array([m for _, _, m in groups])
        d = mass*np.array([3-i for i, _, _ in groups])
        C = np.array(list(cols.values()))
        prob = sol[list(cols)]/sol[n]
        Z = np.column_stack((3-C.sum(1), (3-C.sum(1))*C[:, 0]))
        Q = 2*np.diag(mass)-np.outer(d, d)/10+C.T@(C*prob[:, None])
        B = C.T@(Z*prob[:, None])-np.outer(d, [D, h])/10
        J = np.column_stack((2*np.eye(len(Q))[:, 0], -B))
        S = np.array([[D, h], [h, h]])-np.outer([D, h], [D, h])/10
        G = np.zeros((3, 3))
        G[0, 0], G[1:, 1:] = 1, S/2
        R = np.linalg.solve(Q, J)
        G -= J.T@R/2
        l = np.array([1+(3-x)/10, D/10-x, h/10+x])
        ab = np.r_[l[0], -G[0, 1:]]/G[0, 0]
        H += sol[n]*(G[1:, 1:]-np.outer(G[1:, 0], G[0, 1:])/G[0, 0])
        L += sol[n]*(l[1:]-l[0]*G[0, 1:]/G[0, 0])
        responses[t] = ab, R
        test(lp.le["test", it, t], D, t, data, ab[0], R[:, 0]*ab[0], (0, 0))
    if sol is None:
        return
    bc = np.linalg.lstsq(H, L, rcond=1e-9)[0]
    row = lp.le["test", it, "all"]
    for t, (a, z) in responses.items():
        if isinstance(z, np.ndarray):
            a = a@np.r_[1, bc]
            z = z@np.r_[a, bc]
        test(row, D, t, profiles[t], a, z, bc)


def check(D, H):
    lp, profiles = problem(D, H)
    sol = None
    for it in range(40):
        generate(lp, profiles, D, it, sol)
        res = lp.solve()
        value, den = lp.check(res)
        if value > 0:
            print(f"D={D} H={H} rounds={it+1} certified bound {value/den:.7f}", flush=True)
            return
        sol = res.x
    raise ArithmeticError(f"no certificate found for D={D}, H={H}: {res.fun}")


if __name__ == "__main__":
    for D in range(1, 11):
        for H in range(2*D) if D in (2, 3) else [20 if D == 10 else None]:
            check(D, H)
