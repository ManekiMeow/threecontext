# Ray labellings in C^3 of the known three-context GHZ graphs (RESULTS.md 4.8).
# A ray labelling assigns to each event v a rank-one projector P_v on C^3 with P_v P_w = 0 on every edge.  For every
# optimal Lovasz solution X and every traceless Hermitian T, the vector (tr(T P_v))_v lies in ker X.  So with an
# orthonormal basis N of ker X (n x k, X of maximal rank), P_v - 1/3 = sum_j (M N_v)_j B_j for one real 8 x k matrix M.
# The script solves for M from random starts, lists the labellings found and their images in C^3, and computes
#   rho = number of independent linear dependencies among the event vectors that come from ray labellings.
#   python3 search/ray_labellings.py NAME [STARTS]      NAME in h33 h36 h37 h39 perkel h43 h44 h45 h56, or all
import sys, itertools, math, numpy as np, networkx as nx, cvxpy as cp, scipy.sparse as sp
from scipy.optimize import least_squares
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from affine_ghz import gram
from verify_all import tricayley, tricayley_z2z6
from ks3d_link import kochen_specker

def from_VE(V, E):
    idx = {v: i for i, v in enumerate(V)}; A = np.zeros((len(V), len(V)), dtype=int)
    for u, v in E: A[idx[u], idx[v]] = A[idx[v], idx[u]] = 1
    return A, np.array([v[0] for v in V])

def net_graph(q, r):
    G, H, nP, nL = gram(q, r)
    return nx.to_numpy_array(H, dtype=int), np.array([0] * nP + [1] * nL + [2] * nL)

GRAPHS = {
    "h33": lambda: net_graph(3, 4),
    "h36": lambda: from_VE(*tricayley_z2z6((((0, 0), (0, 3), (0, 4), (1, 4)), ((0, 0), (0, 3), (0, 4), (1, 4)),
                                            ((0, 1), (1, 0), (1, 1), (1, 3))))),
    "h37": lambda: from_VE(*tricayley(13, ((0, 1, 3, 9), (0, 1, 4), (1, 2, 5, 7)), removed={(0, 5), (2, 11)})),
    "h39": lambda: from_VE(*tricayley(13, ((0, 1, 3, 9), (0, 1, 10), (1, 6, 8)))),
    "perkel": lambda: from_VE(*tricayley(19, ((1, 7, 11), (4, 9, 6), (16, 17, 5)))),
    "h43": lambda: net_graph(4, 3), "h44": lambda: net_graph(4, 4), "h45": lambda: net_graph(4, 5),
    "h56": lambda: net_graph(5, 6),
}

def lovasz(A):
    n = len(A); E = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    rows = [i * n + i for i in range(n)] + [i * n + j for i, j in E] + [j * n + i for i, j in E]
    cols = list(range(n)) + [n + k for k in range(len(E))] * 2
    B = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n * n, n + len(E)))
    z = cp.Variable(n + len(E)); X = cp.reshape(B @ z, (n, n), order="F")
    p = cp.Problem(cp.Maximize(cp.sum(z[:n]) + 2 * cp.sum(z[n:])), [X >> 0, cp.sum(z[:n]) == 1])
    p.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    return p.value, (B @ z.value).reshape(n, n)

# orthonormal basis of the traceless Hermitian 3 x 3 matrices (Gell-Mann matrices / sqrt 2)
def gellmann():
    B = []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        S = np.zeros((3, 3), complex); S[i, j] = S[j, i] = 1; B.append(S / math.sqrt(2))
        S = np.zeros((3, 3), complex); S[i, j] = -1j; S[j, i] = 1j; B.append(S / math.sqrt(2))
    B.append(np.diag([1, -1, 0]) / math.sqrt(2)); B.append(np.diag([1, 1, -2]) / math.sqrt(6))
    return np.array(B)
GM = gellmann()

def solve_labelling(N, edges, rng, M0=None):
    n, k = N.shape; iu = np.triu_indices(3)
    def Q(m): return np.einsum("vj,jab->vab", N @ m.reshape(8, k).T, GM)
    def res(m):
        q = Q(m); r = q @ q - q / 3 - (2 / 9) * np.eye(3)
        r = r[:, iu[0], iu[1]]
        e = np.einsum("eab,eba->e", q[edges[:, 0]], q[edges[:, 1]]).real + 1 / 3
        return np.concatenate([r.real.ravel(), r.imag.ravel(), e])
    m0 = rng.normal(size=8 * k) * math.sqrt(2 / 3 / 8 * n / k) if M0 is None else M0
    s = least_squares(res, m0, method="trf", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
    return s.x.reshape(8, k), 2 * s.cost, Q(s.x) + np.eye(3) / 3

def describe(P, ctx):
    """Distinct rays of a labelling, the orthogonality graph of the image and its basic properties."""
    rays = [np.linalg.eigh(p)[1][:, -1] for p in P]; reps = []; lab = []
    for r in rays:
        for i, s in enumerate(reps):
            if abs(abs(np.vdot(r, s)) - 1) < 1e-8: lab.append(i); break
        else: reps.append(r); lab.append(len(reps) - 1)
    R = np.array(reps); G = np.abs(R.conj() @ R.T); O = (G < 1e-4).astype(int); np.fill_diagonal(O, 0)
    tri = [t for t in itertools.combinations(range(len(R)), 3) if O[t[0], t[1]] and O[t[0], t[2]] and O[t[1], t[2]]]
    per = tuple(len({l for l, c in zip(lab, ctx) if c == k}) for k in range(3))
    return R, O, tri, per, lab

def three_colourable(O):
    n = len(O); col = [-1] * n
    def rec(i):
        if i == n: return True
        for c in range(3):
            if all(not (O[i, j] and col[j] == c) for j in range(i)):
                col[i] = c
                if rec(i + 1): return True
        col[i] = -1; return False
    return rec(0)

def sic_value(R, O):
    """max over weights w >= 0 with w(I) <= 1 on every set I of pairwise non-orthogonal rays of the smallest
    eigenvalue of sum_i w_i P_i.  A value above 1 is a noncontextuality inequality violated by every state."""
    m = len(R); comp = nx.complement(nx.from_numpy_array(O)); w = cp.Variable(m, nonneg=True); t = cp.Variable()
    S = sum(w[i] * np.outer(R[i], R[i].conj()) for i in range(m))
    cons = [S - t * np.eye(3) >> 0] + [cp.sum(w[list(I)]) <= 1 for I in nx.find_cliques(comp)]
    p = cp.Problem(cp.Maximize(t), cons); p.solve(solver=cp.CLARABEL)
    return p.value

def run(name, starts):
    A, ctx = GRAPHS[name](); n = len(A); rng = np.random.default_rng(1)
    val, X = lovasz(A); ev, U = np.linalg.eigh(X); k = int(np.sum(ev < 1e-7)); N = U[:, :k]
    if k == 2:                                       # the kernel is that of the 3-colouring; use it exactly
        N = np.linalg.qr(np.array([(ctx == 0) * 1.0 - (ctx == 1), (ctx == 1) * 1.0 - (ctx == 2)]).T)[0]
        assert np.abs(X @ N).max() < 1e-6
    edges = np.array([(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]])
    print(f"{name}: n = {n}, contexts {tuple(int((ctx == i).sum()) for i in range(3))}, edges {len(edges)}, "
          f"triangles {int(np.trace(A @ A @ A)) // 6}, theta = {val:.8f}")
    print(f"   optimal X: rank {n - k} (eigenvalues {ev[k - 1]:.1e} | {ev[k]:.1e}), kernel dimension {k}")
    found = {}; rows = []
    for s in range(starts):
        M, cost, P = solve_labelling(N, edges, rng)
        if cost > 1e-9: continue                     # the kernel basis is accurate to about 1e-7
        R, O, tri, per, lab = describe(P, ctx)
        if max(abs(np.vdot(R[lab[i]], R[lab[j]])) for i, j in edges) > 1e-4: continue
        rows.append(M)
        key = (len(R), per, int(O.sum()) // 2, len(tri), int(np.linalg.matrix_rank(M, tol=1e-4)))
        found.setdefault(key, [0, R, O, tri])[0] += 1
    rho = np.linalg.matrix_rank(np.vstack(rows), tol=1e-4) if rows else 0
    print(f"   labellings found in {len(rows)} of {starts} starts; rho = {rho}; n - 2 rho - 7 = {n - 2 * rho - 7}")
    print("   rays (per context) | orthogonal pairs | bases | dependencies | times | 3-colourable | KS | SIC value")
    for key in sorted(found, reverse=True)[:12]:
        cnt, R, O, tri = found[key]
        col = three_colourable(O); ks = kochen_specker(O, tri) if tri else False
        sv = sic_value(R, O) if len(R) <= 40 else float("nan")
        print(f"   {key[0]:3d} {str(key[1]):13s} | {key[2]:4d} | {key[3]:3d} | {key[4]} | {cnt:4d} | {str(col):5s} | "
              f"{str(ks):5s} | {sv:.4f}")
    return found

if __name__ == "__main__":
    names = list(GRAPHS) if sys.argv[1] == "all" else [sys.argv[1]]
    for nm in names: run(nm, int(sys.argv[2]) if len(sys.argv) > 2 else 200); print(flush=True)
