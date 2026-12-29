# Usage: python3 search/pair_examples/exactcert.py REALIZATION.json OUT.json [TOL]; REALIZATION.json has adjacency, context, prob, gram.
# Exact certificate theta(complement H) >= 3 for a 3-context graph H with a numerical optimum B0.
# B is parametrised by its edge entries y_e; the diagonal is forced by the balance conditions
# B_ii = sum_{j in N_l(i)} B_ij for both other contexts l.  Then B v1 = B v2 = 0 for the context-difference
# vectors, <J,B> = 3 tr B, and B >= 0 is checked exactly (Bareiss) on B + v1 v1^T + v2 v2^T.
import numpy as np, json, sys, os, time
from fractions import Fraction
import scipy.linalg as sl
os.environ.setdefault("OMP_NUM_THREADS", "1")

def load(path):
    d = json.load(open(path)); A = np.array(d["adjacency"]); ctx = np.array(d["context"])
    c = np.array(d["prob"]); G = np.array(d["gram"]); s = np.sqrt(c)
    return A, ctx, np.outer(s, s)*G/3

def structure(A, ctx):
    n = len(A); E = [(i, j) for i in range(n) for j in range(i+1, n) if A[i, j]]
    eidx = {e: k for k, e in enumerate(E)}
    M = np.zeros((n, len(E)))            # balance: sum_{N_l(i)} y - sum_{N_m(i)} y = 0
    for i in range(n):
        others = [k for k in range(3) if k != ctx[i]]
        for j in range(n):
            if A[i, j]:
                e = eidx[(min(i, j), max(i, j))]; M[i, e] = 1 if ctx[j] == others[0] else -1
    return E, eidx, M

def centre(A, ctx, E, M, tol=1e-10):
    """maximise lambda_min of B on K = {x: context sums equal} over the optimal face (tr B = 1)."""
    import cvxpy as cp
    n = len(A); I = [np.where(ctx == k)[0] for k in range(3)]
    y = cp.Variable(len(E)); lam = cp.Variable()
    # B as affine expression
    rows, cols, vals = [], [], []
    for k, (i, j) in enumerate(E):
        rows += [i*n+j, j*n+i]; cols += [k, k]; vals += [1.0, 1.0]
    # diagonal: B_ii = sum over first other context neighbours
    for i in range(n):
        others = [k for k in range(3) if k != ctx[i]]
        for j in range(n):
            if A[i, j] and ctx[j] == others[0]:
                e = E.index((min(i, j), max(i, j))); rows.append(i*n+i); cols.append(e); vals.append(1.0)
    import scipy.sparse as sp
    L = sp.csr_matrix((vals, (rows, cols)), shape=(n*n, len(E)))
    B = cp.reshape(L @ y, (n, n), order="C")
    v1 = np.zeros(n); v1[I[0]] = 1; v1[I[1]] = -1; v2 = np.zeros(n); v2[I[1]] = 1; v2[I[2]] = -1
    U = sl.null_space(np.vstack([v1, v2]))          # orthonormal basis of K
    cons = [M @ y == 0, cp.trace(B) == 1, U.T @ B @ U - lam*np.eye(n-2) >> 0]
    p = cp.Problem(cp.Maximize(lam), cons)
    p.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, max_iter=500)
    return y.value, lam.value

def frac_solve(Mp, rhs):
    """exact solve Mp x = rhs, Mp square (list of lists of ints), rhs list of Fractions"""
    m = len(Mp); Aug = [[Fraction(int(v)) for v in row] + [rhs[r]] for r, row in enumerate(Mp)]
    for col in range(m):
        piv = next(r for r in range(col, m) if Aug[r][col] != 0)
        Aug[col], Aug[piv] = Aug[piv], Aug[col]
        pv = Aug[col][col]
        for r in range(m):
            if r != col and Aug[r][col] != 0:
                f = Aug[r][col]/pv; Aug[r] = [a - f*b for a, b in zip(Aug[r], Aug[col])]
    return [Aug[r][m]/Aug[r][r] for r in range(m)]

def bareiss_minors(Mint):
    """leading principal minors of an integer matrix by fraction-free Gaussian elimination (no pivoting)"""
    n = len(Mint); a = [row[:] for row in Mint]; prev = 1; minors = []
    for k in range(n):
        if a[k][k] == 0: minors.append(0); return minors
        minors.append(a[k][k])
        for i in range(k+1, n):
            for j in range(k+1, n):
                a[i][j] = (a[i][j]*a[k][k] - a[i][k]*a[k][j])//prev
        prev = a[k][k]
    return minors

def certify(A, ctx, y, E, M, denom_bits=64):
    n = len(A); I = [np.where(ctx == k)[0] for k in range(3)]
    # numerical projection onto ker M, then dyadic rounding, then exact correction on pivot columns
    y = y - np.linalg.lstsq(M, M @ y, rcond=None)[0]
    Q, R, piv = sl.qr(M, pivoting=True); r = int((np.abs(np.diag(R)) > 1e-9*abs(R[0, 0])).sum())
    rows = sl.qr(M.T, pivoting=True)[2][:r]          # independent rows of M
    Mr = M[rows]; P = list(piv[:r])                   # pivot columns
    assert np.linalg.matrix_rank(Mr[:, P]) == r and np.linalg.matrix_rank(M) == r
    scale = 2**denom_bits
    yq = [Fraction(int(round(v*scale)), scale) for v in y]
    free = [k for k in range(len(E)) if k not in set(P)]
    rhs = [-sum(Fraction(int(Mr[a, k]))*yq[k] for k in free if Mr[a, k] != 0) for a in range(r)]
    sol = frac_solve([[int(Mr[a, k]) for k in P] for a in range(r)], rhs)
    for t, k in enumerate(P): yq[k] = sol[t]
    # exact checks of all balance rows (including dependent ones)
    for i in range(n):
        assert sum(Fraction(int(M[i, k]))*yq[k] for k in range(len(E)) if M[i, k] != 0) == 0
    Bq = [[Fraction(0)]*n for _ in range(n)]
    for k, (i, j) in enumerate(E): Bq[i][j] = Bq[j][i] = yq[k]
    for i in range(n):
        others = [k for k in range(3) if k != ctx[i]]
        Bq[i][i] = sum(Bq[i][j] for j in range(n) if A[i, j] and ctx[j] == others[0])
        assert Bq[i][i] == sum(Bq[i][j] for j in range(n) if A[i, j] and ctx[j] == others[1])
    tr = sum(Bq[i][i] for i in range(n)); tot = sum(sum(row) for row in Bq)
    assert tot == 3*tr
    v1 = [1 if ctx[i] == 0 else (-1 if ctx[i] == 1 else 0) for i in range(n)]
    v2 = [1 if ctx[i] == 1 else (-1 if ctx[i] == 2 else 0) for i in range(n)]
    L = 1
    for row in Bq:
        for v in row: L = L*v.denominator//np.gcd(L, v.denominator) if False else (L*v.denominator)//__import__("math").gcd(L, v.denominator)
    Bint = [[int(v*L) for v in row] for row in Bq]
    C = [[Bint[i][j] + L*(v1[i]*v1[j] + v2[i]*v2[j]) for j in range(n)] for i in range(n)]
    t = time.time(); mins = bareiss_minors(C)
    pd = len(mins) == n and all(m > 0 for m in mins)
    diag_pos = all(Bq[i][i] > 0 for i in range(n))
    nonzero_edges = all(v != 0 for v in yq)
    return dict(pd=pd, diag_pos=diag_pos, nonzero_edges=nonzero_edges, n=n, rank_M=r, bareiss_time=time.time()-t,
                min_log2_minor_ratio=min((mins[k].bit_length() - (mins[k-1].bit_length() if k else 0)) for k in range(len(mins))),
                trace=float(tr), sum=float(tot), yq=yq, L=L, Bq=Bq)

if __name__ == "__main__":
    path = sys.argv[1]; out = sys.argv[2]
    A, ctx, B0 = load(path); E, eidx, M = structure(A, ctx)
    y = np.array([B0[i, j] for (i, j) in E])
    if len(sys.argv) > 3:
        t = time.time(); y, lam = centre(A, ctx, E, M, tol=float(sys.argv[3])); print("centring SDP: lambda_min on K = %.3e  (%.1fs)" % (lam, time.time()-t), flush=True)
    res = certify(A, ctx, y, E, M)
    print({k: v for k, v in res.items() if k not in ("yq", "Bq", "L")})
    if res["pd"] and res["diag_pos"]:
        json.dump({"adjacency": A.tolist(), "context": ctx.tolist(), "edges": E,
                   "edge_values": [str(v) for v in res["yq"]],
                   "note": "B_ij = edge_values on edges, B_ii = sum of B_ij over the neighbours of i in either other context; "
                           "B >= 0 with kernel spanned by the context-difference vectors, <J,B> = 3 tr B, so theta(complement H) = 3"},
                  open(out, "w"))
        print("certificate written to", out)
