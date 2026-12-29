"""Self-testing with H33 (Theorem 86 and Proposition 87, RESULTS.md §2.1).

Theta SDP of the exclusivity graph Hbar of H33 (index 0 = the state, 1..33 = events):
    max sum_i X_ii   s.t.  X_00 = 1,  X_ii = X_0i,  X_ij = 0 for exclusive (orthogonal) pairs,  X >= 0.
For any quantum realization (state psi after purification, projections P_i, P_i P_j = 0 on exclusive pairs) the
Gram matrix of (psi, P_1 psi, ..., P_33 psi) is feasible, with objective sum_i <psi|P_i|psi>.

(a) The ideal X* is rational: probabilities 1/9 (points), 1/12 (lines), 1/36 on point-line edges, 1/24 on line-line
    edges.  Exact checks: feasibility, value 3, rank 20.
(b) Uniqueness of the optimum: with U a basis of range X*, M -> A(U M U^T) must be injective on symmetric 20x20 M.
    Checked exactly as full column rank modulo a prime (which implies full rank over Q).
(c) An exact Aut(H33)-invariant dual certificate Z (rational) with Z X* = 0, Z >= 0, rank Z = 14 = 34 - rank X*
    (strict complementarity), and the constants of the robust bound
        ||X - X*||_F <= (1 + ||A||/sigma) (sqrt(8 eps/lambda) + eps/lambda)       if sum_i X_ii >= 3 - eps.
(d) The true worst-case deviation of each entry type at value 3 - eps (numerical SDPs), to compare with (c).

usage: python3 search/self_test.py      (about a minute)
"""
import os
import sys
import warnings
from fractions import Fraction as Fr
from itertools import combinations

import cvxpy as cp
import numpy as np
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from affine_ghz import net  # noqa: E402

warnings.filterwarnings("ignore", category=UserWarning)   # Clarabel flags 'inaccurate' near eps = 1e-5

pts, lines = net(3, 4)
P, L = 9, 12
N = P + 2 * L                                     # 33 events: points, B-lines, C-lines


def kind(i):
    return "P" if i < P else ("B" if i < P + L else "C")


def line(i):
    return lines[(i - P) % L]


def orbital(i, j):
    """Orbital of the event pair (i, j) under Aut(H33) = AGL(2,3) x (B <-> C swap)."""
    ki, kj = kind(i), kind(j)
    if ki == "P" and kj == "P":
        return "PP"
    if "P" in (ki, kj):
        p, l = (i, j) if ki == "P" else (j, i)
        return "PL_inc" if pts[p] in line(l)[1] else "PL_non"
    (mi, Li), (mj, Lj) = line(i), line(j)
    if ki == kj:
        return "LL_par" if mi == mj else "LL_int"
    if Li == Lj:
        return "BC_same"
    return "BC_par" if mi == mj else "BC_int"


EDGE = {"PL_inc", "BC_par"}                       # non-orthogonal pairs (edges of H33)
pairs = list(combinations(range(N), 2))
excl = [(i, j) for i, j in pairs if orbital(i, j) not in EDGE]
assert len(pairs) - len(excl) == 96

# ---------- (a) the ideal X*
c = [Fr(1, 9)] * P + [Fr(1, 12)] * (2 * L)
Xs = [[Fr(0)] * (N + 1) for _ in range(N + 1)]
Xs[0][0] = Fr(1)
for i in range(N):
    Xs[0][i + 1] = Xs[i + 1][0] = Xs[i + 1][i + 1] = c[i]
for i, j in pairs:
    o = orbital(i, j)
    if o in EDGE:
        Xs[i + 1][j + 1] = Xs[j + 1][i + 1] = Fr(1, 36) if o == "PL_inc" else Fr(1, 24)
Xq = sp.Matrix(Xs)
print(f"(a) X*: value {sum(c)}, rank {Xq.rank()}, exclusive pairs {len(excl)}, "
      f"PSD {all(ev >= 0 for ev in Xq.eigenvals())}")

# ---------- (b) uniqueness: injectivity on the range face, exact modulo a prime
U = sp.Matrix.hstack(*Xq.columnspace())
U = U * sp.ilcm(*[x.q for x in U])               # integer basis of range X*
r = U.shape[1]
Ui = np.array(U, dtype=np.int64)
sym = [(a, b) for a in range(r) for b in range(a, r)]


def constraint_rows(D):
    """A(D) for a symmetric (N+1)x(N+1) matrix D (integer entries)."""
    out = [D[0, 0]] + [D[i, i] - D[0, i] for i in range(1, N + 1)] + [D[i + 1, j + 1] for i, j in excl]
    return out


cols = []
for a, b in sym:
    D = np.outer(Ui[:, a], Ui[:, b])
    if a != b:
        D = D + D.T
    cols.append(constraint_rows(D))
Amod = np.array(cols, dtype=object).T
PR = 2147483629                                   # prime


def rank_mod(Mx, p):
    Mx = np.array([[int(x) % p for x in row] for row in Mx], dtype=np.int64)
    rk, rows, ncols = 0, Mx.shape[0], Mx.shape[1]
    for col in range(ncols):
        piv = next((k for k in range(rk, rows) if Mx[k, col]), None)
        if piv is None:
            continue
        Mx[[rk, piv]] = Mx[[piv, rk]]
        inv = pow(int(Mx[rk, col]), p - 2, p)
        Mx[rk] = (Mx[rk] * inv) % p
        for k in range(rows):
            if k != rk and Mx[k, col]:
                Mx[k] = (Mx[k] - Mx[k, col] * Mx[rk]) % p
        rk += 1
    return rk


rk = rank_mod(Amod, PR)
print(f"(b) uniqueness: rank of M -> A(U M U^T) mod {PR} = {rk} of {len(sym)} "
      f"({'injective: the optimum is unique' if rk == len(sym) else 'NOT injective'})")

# ---------- (c) exact invariant dual certificate
names = ["t", "muP", "muL", "PP", "PL_non", "LL_par", "LL_int", "BC_same", "BC_int"]
sy = dict(zip(names, sp.symbols(names)))
Z = sp.zeros(N + 1, N + 1)
Z[0, 0] = sy["t"]
for i in range(N):
    mu = sy["muP"] if i < P else sy["muL"]
    Z[i + 1, i + 1] = mu - 1
    Z[0, i + 1] = Z[i + 1, 0] = -mu / 2
for i, j in excl:
    Z[i + 1, j + 1] = Z[j + 1, i + 1] = sy[orbital(i, j)]
eqs = list(set(sp.expand(x) for x in Z * Xq) - {0})
sol = sp.solve(eqs, list(sy.values()), dict=True)[0]
free = [s for s in sy.values() if s not in sol]
Zs = Z.subs(sol)
print(f"(c) Z X* = 0 leaves {len(free)} free parameter(s) {free}; t = {sol.get(sy['t'], sy['t'])}")
K = sp.Matrix.hstack(*Xq.nullspace())
Kn = np.array(K, dtype=float)
Kn = np.linalg.qr(Kn)[0]
th = cp.Variable(len(free))
lam = cp.Variable()
f = sp.lambdify(free, Zs, "numpy")
basis = []
z0 = np.array(f(*([0] * len(free))), dtype=float)
for k in range(len(free)):
    e = [0] * len(free)
    e[k] = 1
    basis.append(np.array(f(*e), dtype=float) - z0)
Zc = z0 + sum(th[k] * basis[k] for k in range(len(free)))
cp.Problem(cp.Maximize(lam), [Kn.T @ Zc @ Kn >> lam * np.eye(Kn.shape[1]), cp.norm(th, "inf") <= 50]).solve(
    solver="CLARABEL")
vals = {s: sp.Rational(Fr(float(v)).limit_denominator(64)) for s, v in zip(free, th.value)}
Zex = Zs.subs(vals)
assert Zex * Xq == sp.zeros(N + 1, N + 1)
ev = np.linalg.eigvalsh(np.array(Zex, dtype=float))
nz = ev[ev > 1e-9]
print(f"    rational choice {vals}: Z X* = 0 exactly; eigenvalues min {ev.min():.2e}, rank {len(nz)}, "
      f"lambda = smallest nonzero = {nz.min():.6f}  (exact char. poly. check below)")
cpoly = sp.factor(Zex.charpoly().as_expr())
print(f"    char. poly. of Z = {cpoly}")

# constants of the robust bound, with orthonormal coordinates on symmetric matrices
idx = [(a, b) for a in range(N + 1) for b in range(a, N + 1)]


def svec_functional(rowfun):
    v = np.zeros(len(idx))
    for k, (a, b) in enumerate(idx):
        E = np.zeros((N + 1, N + 1))
        E[a, b] = E[b, a] = 1 if a == b else 1 / np.sqrt(2)
        v[k] = rowfun(E)
    return v


Arows = [lambda E: E[0, 0]] + [lambda E, i=i: E[i, i] - E[0, i] for i in range(1, N + 1)] + \
        [lambda E, i=i, j=j: E[i + 1, j + 1] for i, j in excl]
Amat = np.array([svec_functional(fn) for fn in Arows])
Uo = np.linalg.qr(np.array(U, dtype=float))[0]
Bm = []
for a, b in sym:
    E = np.zeros((r, r))
    E[a, b] = E[b, a] = 1 if a == b else 1 / np.sqrt(2)
    D = Uo @ E @ Uo.T
    Bm.append([fn(D) for fn in Arows])
Bm = np.array(Bm).T
normA = np.linalg.norm(Amat, 2)
sigma = np.linalg.svd(Bm, compute_uv=False).min()
lam_ex = nz.min()
C1 = (1 + normA / sigma) * np.sqrt(8 / lam_ex)
print(f"    ||A|| = {normA:.4f}, sigma = {sigma:.4f}, lambda = {lam_ex:.4f}:  ||X - X*||_F <= {C1:.2f} sqrt(eps) "
      f"+ {(1 + normA / sigma) / lam_ex:.2f} eps")

# ---------- (d) true worst-case deviations
rep = {"c_point": (0, 1), "c_line": (0, P + 1), "point-line edge": (1, P + 1 + next(
    j for j in range(L) if pts[0] in lines[j][1])), "B-C edge": None}
bi = next(j for j in range(L) if True)
cj = next(j for j in range(L) if lines[j][0] == lines[bi][0] and j != bi)
rep["B-C edge"] = (P + 1 + bi, P + L + 1 + cj)
X = cp.Variable((N + 1, N + 1), symmetric=True)
cons = [X >> 0, X[0, 0] == 1] + [X[i, i] == X[0, i] for i in range(1, N + 1)] + \
       [X[i + 1, j + 1] == 0 for i, j in excl]
epsp = cp.Parameter(nonneg=True)
cons.append(cp.sum(cp.diag(X)) - 1 >= 3 - epsp)
print("(d) worst-case |X_ij - X*_ij| at value 3 - eps (numerical SDP), divided by sqrt(eps):")
for eps in (1e-2, 1e-3, 1e-4, 1e-5):
    epsp.value = eps
    row = []
    for name, (a, b) in rep.items():
        ideal = float(Xs[a][b])
        hi = cp.Problem(cp.Maximize(X[a, b]), cons).solve(solver="CLARABEL")
        lo = cp.Problem(cp.Minimize(X[a, b]), cons).solve(solver="CLARABEL")
        row.append(f"{name} {max(hi - ideal, ideal - lo) / np.sqrt(eps):.3f}")
    print(f"    eps = {eps:.0e}: " + ", ".join(row), flush=True)
