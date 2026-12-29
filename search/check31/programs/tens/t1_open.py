"""T1, the two open Grams.  All sign realizations (rows normalized to start with +1), then the bound with both row identities.
S = diag(theta) T diag(eps);  F' = theta F eps satisfies sum_j (T_ij - 3 theta_i eps_j) sqrt(q_j) F'_ij = 0, hence for any u_i
2H <= tr L^-1 + sum_i [ a_i - 2u_i(a_i - theta_i b_i) + lam u_i^2 (10 - 6 theta_i c_i) ],   0 < L <= lam,
a_i = sum_j q_j T_ij (LT)_ij, b_i = 3 sum_j q_j eps_j (LT)_ij, c_i = sum_j q_j eps_j T_ij.
For fixed eps, theta (u may depend on them, not on q) this is affine in q: ten vertices of the capped simplex.  Exact integers."""
import json, itertools, math
import numpy as np
from fractions import Fraction as Fr
from t1_exact import adjugate, quad, TARGET, optimum

def realizations(G, h):
    det, adj = adjugate(G); A = np.array(adj, dtype=np.int64)
    U = np.array([(1,) + t for t in itertools.product((1, -1), repeat=8)], dtype=np.int64)
    n = ((U @ A) * U).sum(1); last = U @ A @ np.array(h)
    ok = (n == det) & (np.abs(last) == det)
    U = U[ok]; last = last[ok] // det
    O = (U @ A @ U.T) == 0
    rows = np.c_[U, last]; out = []
    def rec(part, cand):
        if len(part) == 9: out.append(rows[part]); return
        for k, i in enumerate(cand):
            if len(part) + len(cand) - k < 9: return
            rec(part + [i], [j for j in cand[k + 1:] if O[i, j]])
    rec([], list(range(len(rows))))
    B = np.array([list(G[i]) + [h[i]] for i in range(9)] + [list(h) + [9]])
    for S in out: assert (S.T @ S == B).all()
    return out, len(rows)

EPS = np.array([(1,) + t for t in itertools.product((1, -1), repeat=9)], dtype=np.int64)
S1 = 10 ** 4        # denominators of L and of u
def bound(T, q0, scale):
    w, U = np.linalg.eigh((T * q0) @ T.T); Lf = (U / np.sqrt(w)) @ U.T
    L = np.rint(Lf * S1).astype(np.int64); L = (L + L.T) // 2
    Lam = int(math.ceil(np.linalg.eigvalsh(L.astype(float))[-1])) + 1
    d, adj = adjugate(L.tolist()); assert d > 0
    assert adjugate((Lam * np.eye(9, dtype=np.int64) - L).tolist()) is not None                 # L < lam
    trinv = Fr(sum(adj[i][i] for i in range(9)) * S1, d)
    LT = L @ T; V = np.ones((10, 10), dtype=np.int64) - np.eye(10, dtype=np.int64)               # vertices, times 9
    a = (T * LT) @ V.T; a0 = (T * LT) @ q0 / S1
    worst = None
    for e in EPS:
        b = 3 * (LT * e) @ V.T; c = (T * e) @ V.T; b0 = 3 * (LT * e) @ q0 / S1
        vals = []
        for th in (1, -1):
            u = np.rint(scale * (a0 - th * b0) * S1).astype(np.int64)[:, None]
            # 9 * S1 * S1^2 * term
            vals.append(a * S1 ** 2 - 2 * u * S1 * (a - th * b) + Lam * u * u * (90 - 6 * th * c))
        m = int(np.maximum(*vals).sum(0).max())
        if worst is None or m > worst: worst = m
    return (trinv + Fr(worst, 9 * S1 ** 3)) / 2, Lam

if __name__ == '__main__':
    for c, G, h in json.load(open('t1_open.json')):
        R, nr = realizations(G, h); q, f = optimum(G, h)
        vals = [bound(T, q, .05) for T in R]
        top = max(v for v, _ in vals)
        print('c', c, 'h', h, 'unordered realizations', len(R), 'from', nr, 'rows; nuclear maximum', round(f, 6), 'exact bound with the state identity', float(top), top < TARGET, 'lam', max(l for _, l in vals) / S1)
        assert top < TARGET
    x = (1 - (TARGET - 8) ** 2) / 9
    print('omitted mass >', x, float(x), '; 10 p >', 10 * x)
    assert 10 * x == Fr(2431, 9000)
