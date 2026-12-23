"""Pair reduction for three-context GHZ graphs (RESULTS.md 3.10, exclusions/13-pair-reduction.md).

Two contexts A, B of a GHZ graph H induce a bipartite graph Gamma = H[A u B] (edges = non-orthogonal pairs).
H_Gamma is Gamma plus one vertex v_R for every maximal independent set R of Gamma, joined to the vertices of R.
Sending an event c of the third context to v_R for a maximal independent R containing N(c) is a homomorphism
H -> H_Gamma, and H_Gamma is triangle-free and 3-coloured by (A, B, {v_R}).  Hence (Proposition 3.52)

    a GHZ graph H with H[A u B] = Gamma exists  iff  theta(complement of H_Gamma) = 3.

theta(complement of H_Gamma) is computed without listing the v_R as vertices.  In the form
    theta(complement H) = min ||y_0||^2  s.t.  <y_0, y_v> = ||y_v||^2 = 1,  y_v ⟂ y_w on edges of H,
a vertex v_R can be added iff y_0 has distance >= 1 from span{y_x : x in R}.  By a Schur complement this is the
linear matrix inequality  Y[{0} u R] - e_0 e_0^T >= 0  on the Gram matrix Y of (y_0, y_x).  The R-constraints are
added by cutting planes (the most violated ones first) until none is violated.

  python3 search/pair_reduction.py validate          H33's pairs: points x lines (9,12) and lines x lines (12,12)
  python3 search/pair_reduction.py pieces P L        pieces of PG(2,3) with P points and L lines removed, up to
                                                     isomorphism (sides labelled), with theta(complement of H_Gamma)
  python3 search/pair_reduction.py shrink P L K      greedy elimination of third-context events, starting from all
                                                     maximal independent sets, for the K-th best piece (K = 0, 1, ...)

The (12,12) validation takes about a minute; 'pieces 3 3' about two minutes on four cores.
"""
import itertools, math, sys, time, json
import numpy as np, scipy.sparse as sp, clarabel, networkx as nx, cvxpy as cp
from multiprocessing import Pool


def maximal_independent_sets(N):
    """Maximal independent sets of the bipartite graph with biadjacency N (|A| x |B|), as lists of vertex indices
    (A = 0..m-1, B = m..m+n-1).  Every one has the form X = A - N(Y), Y = B - N(X); Y ranges over complements of
    unions of neighbourhoods of A-vertices."""
    m, n = N.shape
    rows = [sum(1 << j for j in range(n) if N[i, j]) for i in range(m)]
    cols = [sum(1 << i for i in range(m) if N[i, j]) for j in range(n)]
    unions = {0}
    for r in rows: unions |= {u | r for u in unions}
    out = []
    for u in unions:
        Y = ((1 << n) - 1) & ~u
        X = sum(1 << i for i in range(m) if rows[i] & Y == 0)
        NX = 0
        for i in range(m):
            if X >> i & 1: NX |= rows[i]
        NY = 0
        for j in range(n):
            if Y >> j & 1: NY |= cols[j]
        if Y == ((1 << n) - 1) & ~NX and X == ((1 << m) - 1) & ~NY:
            out.append([i for i in range(m) if X >> i & 1] + [m + j for j in range(n) if Y >> j & 1])
    return out


class PairSDP:
    """theta(complement of H_Gamma) for the biadjacency matrix N of Gamma.  Index 0 is y_0, 1..m are A, m+1.. B."""

    def __init__(self, N):
        self.N = np.array(N); m, n = self.N.shape; self.m, self.n, self.v = m, n, 1 + m + n
        self.R = maximal_independent_sets(self.N)
        self.idx = {(0, 0): 0}; k = 1                  # free entries: lambda, and Y_xy for non-edges x != y
        for x, y in itertools.combinations(range(1, self.v), 2):
            if x <= m < y and self.N[x - 1, y - 1 - m]: continue  # edge of Gamma: Y_xy = 0
            self.idx[(x, y)] = k; k += 1
        self.nv = k

    def _block(self, verts, lower):
        """svec rows of  s = b - A z  for the block Y[verts] (minus e_0 e_0^T if lower)."""
        r, c, v, b = [], [], [], []
        for t, (i, j) in enumerate((i, j) for j in range(len(verts)) for i in range(j + 1)):
            x, y = sorted((verts[i], verts[j])); sc = 1.0 if i == j else math.sqrt(2)
            if x == 0 and y > 0: b.append(sc)                       # Y_0x = 1
            elif x == y and x > 0: b.append(1.0)                    # Y_xx = 1
            elif (x, y) in self.idx:
                r.append(t); c.append(self.idx[(x, y)]); v.append(-sc); b.append(-1.0 if lower and x == y == 0 else 0.0)
            else: b.append(0.0)                                     # edge: Y_xy = 0
        return sp.csc_matrix((v, (r, c)), shape=(len(b), self.nv)), np.array(b)

    def gram(self, z):
        Y = np.eye(self.v); Y[0, 1:] = Y[1:, 0] = 1
        for (x, y), k in self.idx.items(): Y[x, y] = Y[y, x] = z[k]
        return Y

    def solve(self, start=60, add=40, tol=1e-8, verbose=False):
        order = sorted(range(len(self.R)), key=lambda i: -len(self.R[i])); act = order[:start]
        while True:
            blocks = [(list(range(self.v)), False)] + [([0] + [x + 1 for x in self.R[i]], True) for i in act]
            As, bs, cones = [], [], []
            for verts, lower in blocks:
                A, b = self._block(verts, lower); As.append(A); bs.append(b)
                cones.append(clarabel.PSDTriangleConeT(len(verts)))
            q = np.zeros(self.nv); q[0] = 1
            st = clarabel.DefaultSettings(); st.verbose = False; st.max_threads = 1
            st.tol_gap_abs = st.tol_gap_rel = st.tol_feas = tol
            sol = clarabel.DefaultSolver(sp.csc_matrix((self.nv, self.nv)), q, sp.vstack(As).tocsc(),
                                         np.concatenate(bs), cones, st).solve()
            z = np.array(sol.x); Y = self.gram(z); viol = []
            for i, R in enumerate(self.R):
                if i in act: continue
                verts = [0] + [x + 1 for x in R]; M = Y[np.ix_(verts, verts)].copy(); M[0, 0] -= 1
                e = np.linalg.eigvalsh(M)[0]
                if e < -1e-6: viol.append((e, i))
            if verbose: print("active %d  value %.9f  violated %d" % (len(act), z[0], len(viol)), flush=True)
            if not viol: break
            act += [i for e, i in sorted(viol)[:add]]
        self.Y, self.active = Y, act
        return z[0]


def h33_pairs():
    """The (9,12) points x lines incidence of AG(2,3) and the (12,12) 'distinct parallel lines' pair of H33."""
    pts = [(x, y) for x in range(3) for y in range(3)]; lines = []
    for d in [(0, 1), (1, 0), (1, 1), (1, 2)]:
        seen = set()
        for p in pts:
            L = frozenset(((p[0] + t * d[0]) % 3, (p[1] + t * d[1]) % 3) for t in range(3))
            if L not in seen: seen.add(L); lines.append((d, L))
    N = np.array([[int(p in L) for d, L in lines] for p in pts])
    M = np.array([[int(d == e and L != K) for e, K in lines] for d, L in lines])
    return N, M


# PG(2,3): points and lines are the 13 normalised nonzero vectors of F_3^3; p on l iff p.l = 0.
PG = [v for v in itertools.product(range(3), repeat=3) if any(v) and next(x for x in v if x) == 1]
INC = np.array([[int(sum(a * b for a, b in zip(p, l)) % 3 == 0) for l in PG] for p in PG])


def collineations():
    """Point permutations of the 5616 elements of PGL(3,3) (they act on lines by the inverse transpose)."""
    pos = {v: i for i, v in enumerate(PG)}; norm = lambda v: tuple((x * next(y for y in v if y)) % 3 for x in v)
    perms = []
    for M in itertools.product(range(3), repeat=9):
        M = np.array(M).reshape(3, 3)
        if round(np.linalg.det(M)) % 3 == 0 or next(x for x in M.flatten() if x) != 1: continue
        perms.append([pos[norm(tuple(M @ np.array(p) % 3))] for p in PG])
    return np.array(perms)


def point_set_orbits(P, perms):
    """Representatives of the PGL(3,3)-orbits of P-subsets of points."""
    reps = {}
    for S in itertools.combinations(range(13), P):
        key = (1 << perms[:, list(S)]).sum(1).min() if P else 0
        reps.setdefault(int(key), S)
    return list(reps.values())


def bip_graph(N):
    m, n = N.shape; G = nx.Graph()
    G.add_nodes_from((i, {"s": 0}) for i in range(m)); G.add_nodes_from((m + j, {"s": 1}) for j in range(n))
    G.add_edges_from((i, m + j) for i in range(m) for j in range(n) if N[i, j])
    return G


def pieces(P, L):
    """All pieces of PG(2,3) with P points and L lines removed, up to isomorphism of Gamma (sides labelled)."""
    perms = collineations(); buckets = {}; out = []
    for S in point_set_orbits(P, perms):
        for T in itertools.combinations(range(13), L):
            a = [p for p in range(13) if p not in S]; b = [l for l in range(13) if l not in T]
            N = INC[np.ix_(a, b)]
            if N.sum(0).min() == 0 or N.sum(1).min() == 0: continue
            G = bip_graph(N); h = nx.weisfeiler_lehman_graph_hash(G, node_attr="s", iterations=4)
            same = lambda u, v: u["s"] == v["s"]
            if any(nx.is_isomorphic(G, G2, node_match=same) for G2 in buckets.get(h, [])): continue
            buckets.setdefault(h, []).append(G)
            flags = sum(INC[p, l] for p in S for l in T)
            out.append((N, S, T, flags))
    return out


def _value(item):
    N, S, T, flags = item; return PairSDP(N).solve(), flags, S, T, N


def lovasz_primal(A):
    """max sum B, B >= 0, tr B = 1, B supported on the diagonal and the edges (= theta(complement of A))."""
    n = len(A); E = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    rows = [i * n + i for i in range(n)] + [i * n + j for i, j in E] + [j * n + i for i, j in E]
    cols = list(range(n)) + [n + k for k in range(len(E))] * 2
    Bm = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n * n, n + len(E)))
    z = cp.Variable(n + len(E)); X = cp.reshape(Bm @ z, (n, n), order="F")
    p = cp.Problem(cp.Maximize(cp.sum(z[:n]) + 2 * cp.sum(z[n:])), [X >> 0, cp.sum(z[:n]) == 1])
    p.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    return p.value, (Bm @ z.value).reshape(n, n)


def full_graph(N, Rs):
    m, n = N.shape; V = m + n + len(Rs); A = np.zeros((V, V), int)
    A[:m, m:m + n] = N; A[m:m + n, :m] = N.T
    for k, R in enumerate(Rs):
        for x in R: A[m + n + k, x] = A[x, m + n + k] = 1
    return A


def shrink(N, tol=1e-7):
    """Greedy: drop the lowest-probability third-context events while theta stays above 3 - tol."""
    m, n = N.shape; Rs = maximal_independent_sets(N)
    t, B = lovasz_primal(full_graph(N, Rs)); c = t * np.diag(B)[m + n:]
    print("start: %d maximal independent sets, theta = %.9f" % (len(Rs), t), flush=True)
    while True:
        order = np.argsort(c); done = False
        for k in (len(Rs) // 2, len(Rs) // 4, len(Rs) // 10, 1):
            for st in (range(len(Rs)) if k == 1 else [0]):
                drop = set(order[st:st + max(k, 1)].tolist()); R2 = [R for i, R in enumerate(Rs) if i not in drop]
                t2, B2 = lovasz_primal(full_graph(N, R2))
                if t2 > 3 - tol:
                    Rs, t, c, done = R2, t2, t2 * np.diag(B2)[m + n:], True; break
            if done: break
        print("|C| = %d  theta = %.9f  largest c: %s" % (len(Rs), t, np.round(np.sort(c)[::-1][:8], 4)), flush=True)
        if not done: return Rs, c, t


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "validate"
    if mode == "validate":
        for X, name in zip(h33_pairs(), ("points x lines (9,12)", "lines x lines (12,12)")):
            t0 = time.time(); p = PairSDP(X); v = p.solve()
            print("H33 %s: %d maximal independent sets, %d active, theta = %.9f (%.0f s)"
                  % (name, len(p.R), len(p.active), v, time.time() - t0), flush=True)
    elif mode in ("pieces", "shrink"):
        P, L = int(sys.argv[2]), int(sys.argv[3]); items = pieces(P, L)
        with Pool(4) as pool: res = sorted(pool.map(_value, items), key=lambda r: -r[0])
        if mode == "pieces":
            print("PG(2,3) minus %d points and %d lines: %d classes (%d x %d pairs)" % (P, L, len(res), 13 - P, 13 - L))
            for v, flags, S, T, N in res:
                print("  theta = %.6f   removed flags %d   removed points %s lines %s" % (v, flags, S, T))
        else:
            v, flags, S, T, N = res[int(sys.argv[4])]
            print("piece: removed points %s lines %s, theta(H_Gamma) = %.9f" % (S, T, v))
            Rs, c, t = shrink(N)
            print("final third context: %d events, theta = %.9f" % (len(Rs), t))
            json.dump({"N": N.tolist(), "R": Rs, "c": c.tolist(), "theta": t},
                      open("pair_shrink_%d_%d_%d.json" % (P, L, int(sys.argv[4])), "w"))
