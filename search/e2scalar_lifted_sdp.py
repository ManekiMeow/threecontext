"""RESULTS.md Lemma 82: scalar-defect case, lifted SDP test of a fixed 30-event support (contexts 0-9, 10-19, 20-29).

Exact facts used (all probabilities 1/10, E^2 = 1/36 on psi-perp):
  Y = G - I is supported on the edges, every row has sum 1 into each other context,
  spec(Y) = {2, (2/3)^9, (1/3)^9, (-1)^11}, so  -I <= Y - (1/10)J... (see below);
  Z = Y^2 vanishes on edges (triangle-free) and on pairs without a 2-path, has row block sums (2,1,1), tr Z = 20,
  and (Y + 1)(Y - 2/3) <= 0 on the complement of the all-ones vector;
  Emat = Z + Y/2 - I/2 - (3/20)J is the event matrix of E = S - 3/2, with ||Emat||_F^2 = 41/36 and
  sum_y |Emat_xy|^2 = (rho_x + 7/10)/36 for every x, where rho_x = Z_xx.
Relaxation: Z >= Y^2 (Schur), the equalities above that are linear in (Y, Z), and the convex '<=' forms of the norms.
Infeasibility excludes the support (real realizations; set CPLX for complex)."""
import sys
import numpy as np
import cvxpy as cp

N = 30
CTX = np.array([i // 10 for i in range(N)])


def sdp(edges, cplx=False, verbose=False, budgets=True):
    A = np.zeros((N, N), dtype=bool)
    for u, v in edges:
        A[u, v] = A[v, u] = True
    A2 = (A.astype(int) @ A.astype(int)) > 0          # pairs with a 2-path (includes diagonal)
    kw = dict(hermitian=True) if cplx else dict(symmetric=True)
    Y = cp.Variable((N, N), **kw)
    Z = cp.Variable((N, N), **kw)
    J = np.ones((N, N)); I = np.eye(N)
    cons = []
    offY = ~A
    cons.append(Y[offY] == 0)
    offZ = (~A2) | A
    cons.append(Z[offZ] == 0)
    for k in range(3):
        mk = (CTX == k).astype(float)
        for x in range(N):
            if CTX[x] != k:
                cons.append(Y[x, :] @ mk == 1)
        # Z row block sums: 2 into own context, 1 into each other context
        own = np.array([2.0 if CTX[x] == k else 1.0 for x in range(N)])
        cons.append(Z @ mk == own)
    cons.append(cp.trace(Z) == 20)
    cons.append(cp.bmat([[I, Y], [Y.H if cplx else Y.T, Z]]) >> 0)
    cons.append(I + Y - J / 10 >> 0)                                 # X >= 0
    cons.append((2 / 3) * I + (2 / 45) * J - Y >> 0)                 # Y <= 2/3 off the ones vector
    cons.append((2 / 3) * I - Y / 3 + (2 / 15) * J - Z >> 0)         # = (4/9) P_1/3 >= 0
    cons.append((9 / 20) * (Z - Y) + I / 10 - J / 30 >> 0)           # P_-1 >= 0
    cons.append((6 / 5) * Y + (9 / 5) * Z - (3 / 5) * I - (3 / 10) * J >> 0)   # P_2/3 >= 0
    for x in range(N):                                                # Lemma 82(b), convex form
        cons.append(cp.sum_squares(Z[x, :]) <= (7 / 9) * Z[x, x] + 4 / 9)
    if budgets:
        Em = Z + Y / 2 - I / 2 - (3 / 20) * J
        cons.append(cp.sum_squares(Em) <= 41 / 36)
        for x in range(N):
            cons.append(cp.sum_squares(Em[x, :]) <= (Z[x, x] + 0.7) / 36)
    pr = cp.Problem(cp.Minimize(0), cons)
    pr.solve(solver="CLARABEL", verbose=verbose)
    return pr.status


if __name__ == "__main__":
    import json
    # usage: python3 search/e2scalar_lifted_sdp.py SUPPORTS.jsonl   (one JSON edge list per line, vertices 0..29)
    for line in open(sys.argv[1]):
        print(sdp(json.loads(line)), flush=True)
