# Check M := I/4 - (3/4)Y + Y^3 - (9/4) s s^T  equals the Gram of {E g_x} (so PSD, diag (9/4)delta)
# and the cross-context corollary: non-adjacent x,y in different contexts with no 3-walk => c_x + c_y <= 1/9.
from lib import *
import itertools
for R in all_reals():
    G, adj = info(R)
    n = R.n
    Y = G - np.eye(n)
    s = np.sqrt(R.c)
    M = np.eye(n)/4 - 0.75*Y + Y@Y@Y - 2.25*np.outer(s, s)
    EV = R.E @ R.V
    M2 = EV.conj().T @ EV
    ctx = np.zeros(n, int)
    for k in range(3): ctx[R.I[k]] = k
    A = adj.astype(int)
    W3 = A@A@A
    ncross = 0; viol = 0; maxerr = 0
    delta = 1/9 - R.c
    for x, y in itertools.combinations(range(n), 2):
        lhs = abs(M[x, y]); rhs = 2.25*np.sqrt(max(delta[x],0)*max(delta[y],0))
        maxerr = max(maxerr, lhs - rhs)
        if ctx[x] != ctx[y] and not adj[x, y] and W3[x, y] == 0:
            ncross += 1
            if R.c[x] + R.c[y] > 1/9 + 1e-12: viol += 1
    print(R.name, " ||M - Gram(Eg)|| =", np.abs(M - M2).max(), " min eig M =", np.linalg.eigvalsh((M+M.conj().T)/2).min(),
          " max(|M_xy| - bound) =", maxerr, " cross pairs w/o 3-walk:", ncross, " violations:", viol)
