"""RESULTS.md Section 2.7: upper bounds on the dimension d of a three-context GHZ realization.

For each known GHZ graph H (H33, H36, H37, the Z13 39-vertex graph, Perkel) this computes
  N        number of events,
  d_max    largest rank on the optimal face (rank of the interior-point optimum, Section 1.6),
  r_v      largest rank of a strict vector 3-colouring of H (unit vectors, inner product -1/2 on edges),
           i.e. of the dual optimal face {Z >= 0 : Z_xx = 2, Z_xy = -1 on edges},
  r_T      affine dimension of the independent sets K of H with total probability c(K) = 1,
  c_kl     number of connected components of the bipartite graph between contexts k and l,
  rho_k    number of rigid events (probability exactly 1/9) in context k,
  alpha    independence number, and k1 = #{eigenvalues of S that are <= 1},
and compares the realization's d with the bounds of Section 2.7:
  (P68)  d <= N - r_v              (vector colourings; equality iff strict complementarity),
  (C69)  d <= N - r_T              (independent sets of probability 1),
  (P70)  d <= N - min(rho_A + 1, |I_A|) - c_BC   (rigid events and components; best context labelling),
  (inertia)  d <= N - alpha + k1,
  (spectral) 3(d-1)/2 <= N - 3 + sqrt((N - 27) tr S^-1)/2.
Numerical ranks use an eigenvalue gap; the script prints the gap so that the reader can judge it.

usage: python3 search/upper_bounds.py        (a few minutes)
"""
import itertools
import json
import os

import cvxpy as cp
import networkx as nx
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = os.path.dirname(os.path.abspath(__file__))


# ----------------------------------------------------------------------------------------- graphs
def h33():
    pts = [(x, y) for x in range(3) for y in range(3)]
    lines = []
    for dx, dy in ((1, 0), (0, 1), (1, 1), (1, 2)):
        for off in range(3):
            lines.append(frozenset(p for p in pts if ((-dy) % 3 * p[0] + dx * p[1]) % 3 == off))
    lab = {l: i for i, l in enumerate(lines)}
    H = nx.Graph()
    H.add_nodes_from([(0, p) for p in pts] + [(k, lab[l]) for k in (1, 2) for l in lines])
    for p in pts:
        for l in lines:
            if p in l:
                H.add_edge((0, p), (1, lab[l]))
                H.add_edge((0, p), (2, lab[l]))
    for l, m in itertools.product(lines, lines):
        if l != m and not (l & m):
            H.add_edge((1, lab[l]), (2, lab[m]))
    return H


def tri(q, S, removed=()):
    H = nx.Graph()
    H.add_nodes_from((a, x) for a in range(3) for x in range(q) if (a, x) not in removed)
    for a in range(3):
        for x in range(q):
            for s in S[a]:
                u, v = (a, x), ((a + 1) % 3, (x + s) % q)
                if u in H and v in H:
                    H.add_edge(u, v)
    return H


def h36():
    els = [(a, z) for a in range(2) for z in range(6)]
    S = (((0, 0), (0, 3), (0, 4), (1, 4)), ((0, 0), (0, 3), (0, 4), (1, 4)), ((0, 1), (1, 0), (1, 1), (1, 3)))
    H = nx.Graph()
    for k in range(3):
        for g in els:
            for s in S[k]:
                H.add_edge((k, g), ((k + 1) % 3, ((g[0] + s[0]) % 2, (g[1] + s[1]) % 6)))
    return H


def perkel():
    d = json.load(open(os.path.join(HERE, "perkel.json")))
    H = nx.Graph()
    for a, b, _ in d["edges"]:
        H.add_edge(tuple(a), tuple(b))
    return H


GRAPHS = [
    ("H33", h33),
    ("H36", h36),
    ("H37", lambda: tri(13, ((0, 1, 3, 9), (0, 1, 4), (1, 2, 5, 7)), removed={(0, 5), (2, 11)})),
    ("Z13-39", lambda: tri(13, ((0, 1, 3, 9), (0, 1, 10), (1, 6, 8)))),
    ("Perkel", perkel),
]


# ----------------------------------------------------------------------------------------- SDPs
def mask_of(H, nodes):
    idx = {v: i for i, v in enumerate(nodes)}
    n = len(nodes)
    edge = np.zeros((n, n), dtype=bool)
    for u, v in H.edges():
        edge[idx[u], idx[v]] = edge[idx[v], idx[u]] = True
    return edge


def primal(edge):
    """Interior-point optimum of theta(Hbar): max sum B, B psd, tr B = 1, B = 0 off the edges of H."""
    n = len(edge)
    B = cp.Variable((n, n), symmetric=True)
    off = (~edge) & ~np.eye(n, dtype=bool)
    p = cp.Problem(cp.Maximize(cp.sum(B)), [B >> 0, cp.trace(B) == 1, B[off] == 0])
    p.solve(solver="CLARABEL", tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12, max_iter=400)
    return p.value, B.value


def dual_face(edge):
    """A point of the relative interior of {Z psd : Z_xx = 2, Z_xy = -1 on edges} (a feasibility problem:
    the interior-point solver converges to a maximal-rank point)."""
    n = len(edge)
    Z = cp.Variable((n, n), symmetric=True)
    iu = np.triu_indices(n, 1)
    e = edge[iu]
    cons = [Z >> 0, cp.diag(Z) == 2, Z[iu[0][e], iu[1][e]] == -1]
    cp.Problem(cp.Minimize(0), cons).solve(solver="CLARABEL", tol_feas=1e-12, max_iter=400)
    return Z.value


def num_rank(M, rel=1e-6):
    w = np.sort(np.linalg.eigvalsh((M + M.T) / 2))[::-1]
    r = int((w > rel * w[0]).sum())
    gap = (w[r - 1], w[r] if r < len(w) else 0.0)
    return r, gap


# ------------------------------------------------------------------------------- combinatorics
def tight_sets(H, nodes, c, cap=20000):
    """All independent sets K with c(K) = 1 (they are the maximum-weight independent sets, since c(K) <= 1)."""
    n = len(nodes)
    idx = {v: i for i, v in enumerate(nodes)}
    rows = []
    for u, v in H.edges():
        r = np.zeros(n)
        r[idx[u]] = r[idx[v]] = 1
        rows.append(r)
    A = [np.array(rows)]
    lb, ub = [np.zeros(len(rows))], [np.ones(len(rows))]
    out = []
    while len(out) < cap:
        res = milp(-np.asarray(c), constraints=LinearConstraint(np.vstack(A), np.concatenate(lb), np.concatenate(ub)),
                   integrality=np.ones(n), bounds=Bounds(0, 1))
        if res.status != 0 or -res.fun < 1 - 1e-6:
            break
        K = np.round(res.x).astype(int)
        out.append(K)
        A.append(K[None, :].astype(float))           # no-good cut: sum_{x in K} z_x <= |K| - 1
        lb.append(np.array([0.0]))
        ub.append(np.array([K.sum() - 1.0]))
    return out


def alpha(H, nodes):
    n = len(nodes)
    idx = {v: i for i, v in enumerate(nodes)}
    rows = []
    for u, v in H.edges():
        r = np.zeros(n)
        r[idx[u]] = r[idx[v]] = 1
        rows.append(r)
    res = milp(-np.ones(n), constraints=LinearConstraint(np.array(rows), 0, 1), integrality=np.ones(n),
               bounds=Bounds(0, 1))
    return int(round(-res.fun))


def affine_dim(vecs):
    if len(vecs) <= 1:
        return 0
    V = np.array(vecs, dtype=float)
    return int(np.linalg.matrix_rank(V[1:] - V[0]))


# ----------------------------------------------------------------------------------------- main
def analyse(name, H):
    nodes = sorted(H)
    n = len(nodes)
    ctx = np.array([v[0] for v in nodes])
    edge = mask_of(H, nodes)
    assert sum(nx.triangles(H).values()) == 0 and all(ctx[i] != ctx[j] for i, j in zip(*np.nonzero(edge)))
    t, B = primal(edge)
    d, gB = num_rank(B)
    Z = dual_face(edge)
    rv, gZ = num_rank(Z)
    c = 3 * np.diag(B)                                   # event probabilities of the interior-point realization
    G = B / np.sqrt(np.outer(np.diag(B), np.diag(B)))    # Gram matrix of the unit event vectors
    w = np.sort(np.linalg.eigvalsh(G))[::-1]
    assert abs(w[0] - 3) < 1e-6, w[0]
    s = w[1:d]                                           # spectrum of S = A_A + A_B + A_C on psi-perp
    k1 = int((s <= 1 + 1e-7).sum())
    sizes = [int((ctx == k).sum()) for k in range(3)]
    rho = [int(((ctx == k) & (np.abs(c - 1 / 9) < 1e-6)).sum()) for k in range(3)]
    comp = {}
    for k, l in ((0, 1), (0, 2), (1, 2)):
        comp[(k, l)] = nx.number_connected_components(H.subgraph([v for v in nodes if v[0] in (k, l)]))
    K = tight_sets(H, nodes, c)
    rT = affine_dim(K)
    al = alpha(H, nodes)
    p50 = max(min(rho[a] + 1, sizes[a]) + comp[tuple(sorted(set(range(3)) - {a}))] for a in range(3))
    spec = 1 + (2 / 3) * (n - 3 + 0.5 * np.sqrt(max(n - 27, 0) * (1 / s).sum()))
    print(f"\n== {name}: N = {n}, contexts {sizes}, |E| = {H.number_of_edges()}, theta = {t:.9f}")
    print(f"   d_max = {d} (eigenvalue gap {gB[0]:.2e} | {gB[1]:.1e});  r_v = {rv} (gap {gZ[0]:.2e} | {gZ[1]:.1e});"
          f"  d_max + r_v = {d + rv}  {'= N: strictly complementary' if d + rv == n else '< N'}")
    print(f"   ||B Z|| = {np.abs(B @ Z).max():.1e};  probabilities {sorted(set(np.round(c, 6).tolist()))};  rigid per context {rho}")
    print(f"   components c_AB, c_AC, c_BC = {comp[(0, 1)]}, {comp[(0, 2)]}, {comp[(1, 2)]};"
          f"  tight independent sets: {len(K)}, affine dimension r_T = {rT};  alpha = {al};  k1 = {k1}")
    print(f"   bounds on d ({d}):  N-2 = {n - 2}   P68: N-r_v = {n - rv}   C69: N-r_T = {n - rT}   P70: {n - p50}"
          f"   inertia: {n - al + k1}   spectral: {spec:.2f} (tr S^-1 = {(1 / s).sum():.2f})")
    print(f"   lower bounds:  Cor 30: (N+7)/2 = {(n + 7) / 2}   max|I_k|+8 = {max(sizes) + 8}   alpha + #(s<1) = "
          f"{al + int((s < 1 - 1e-7).sum())}")
    return dict(name=name, N=n, d=d, rv=rv, rT=rT)


def psd_rank(A):
    """Exact symmetric Gaussian elimination over Fractions: (is PSD, rank)."""
    n = len(A)
    A = [row[:] for row in A]
    r = 0
    for i in range(n):
        if A[i][i] < 0:
            return False, None
        if A[i][i] == 0:
            if any(A[i][j] != 0 for j in range(i + 1, n)):
                return False, None
            continue
        r += 1
        for j in range(i + 1, n):
            if A[j][i] != 0:
                q = A[j][i] / A[i][i]
                for k in range(i, n):
                    A[j][k] -= q * A[i][k]
    return True, r


def is_colouring(Z, edge):
    n = len(Z)
    return all(Z[i][i] == 2 for i in range(n)) and all(Z[i][j] == -1 for i in range(n) for j in range(n) if edge[i, j])


def exact_checks():
    """Exact strict vector 3-colourings of maximal rank for H33, H36 and Perkel (Proposition 68 / Corollary 69)."""
    from fractions import Fraction as Fr
    # H33: one point of a one-parameter family of rank-13 colourings
    H = h33()
    nodes = sorted(H)
    n = len(nodes)
    E = mask_of(H, nodes)
    ctx = [v[0] for v in nodes]
    pts = [i for i in range(n) if ctx[i] == 0]
    line = {i: frozenset(p for p in pts if E[i, p]) for i in range(n) if ctx[i] > 0}

    def z(i, j):
        if i == j:
            return Fr(2)
        if E[i, j]:
            return Fr(-1)
        if ctx[i] == ctx[j] == 0:
            return Fr(1, 2)                           # two points
        if 0 in (ctx[i], ctx[j]):
            return Fr(0)                              # a point off a line
        if line[i] == line[j]:
            return Fr(1)                              # the B- and C-copies of one line
        return Fr(0) if not (line[i] & line[j]) else Fr(1, 6)   # parallel (same context) / intersecting
    Z = [[z(i, j) for j in range(n)] for i in range(n)]
    ok, r = psd_rank(Z)
    # the exact realization: Gram 1/sqrt12 on point-line edges, 1/2 on line-line edges; <g|psi> = 1/3, 1/sqrt12
    G = np.eye(n)
    for i, j in zip(*np.nonzero(E)):
        G[i, j] = 1 / np.sqrt(12) if 0 in (ctx[i], ctx[j]) else 0.5
    a = np.array([1 / 3 if k == 0 else 1 / np.sqrt(12) for k in ctx])
    B = np.outer(a, a) * G / 3
    print(f"\nH33: explicit colouring (2 diag, -1 edges, 1/2 point-point, 0 point-off-line, 0 parallel lines,"
          f" 1/6 intersecting lines, 1 two copies of a line): colouring {is_colouring(Z, E)}, PSD {ok}, rank {r};"
          f"  ||Z B|| = {np.abs(np.array(Z, dtype=float) @ B).max():.1e};  hence d <= {n - r} for every realization")
    # H36: (36/5) times the projection onto the -4 eigenspace of the adjacency matrix
    H = h36()
    nodes = sorted(H)
    n = len(nodes)
    E = mask_of(H, nodes)
    A = E.astype(int)
    P288 = -(A @ A @ A - 10 * A @ A + 16 * A)        # 288 P_{-4}, since the spectrum is {8, 2, 0, -4}
    Z = [[Fr(int(P288[i, j]), 40) for j in range(n)] for i in range(n)]
    ok, r = psd_rank(Z)
    print(f"H36: Z = (36/5) P_(-4) = -(A^3 - 10A^2 + 16A)/40: colouring {is_colouring(Z, E)}, PSD {ok}, rank {r};"
          f"  hence d <= {n - r} for every realization")
    # Perkel: the maximum independent sets carry a uniform fractional 3-colouring
    H = perkel()
    nodes = sorted(H)
    n = len(nodes)
    E = mask_of(H, nodes)
    idx = {v: i for i, v in enumerate(nodes)}
    Ks = [[idx[v] for v in q] for q in nx.find_cliques(nx.complement(H)) if len(q) == 19]
    cover = np.zeros(n, dtype=int)
    for q in Ks:
        cover[q] += 1
    m = int(cover[0])
    assert len(set(cover.tolist())) == 1 and 3 * m == len(Ks)
    Z = [[Fr(-1)] * n for _ in range(n)]
    for q in Ks:
        for i in q:
            for j in q:
                Z[i][j] += Fr(3, m)
    ok, r = psd_rank(Z)
    print(f"Perkel: {len(Ks)} independent 19-sets, each vertex in {m}; Z = (3/{m}) sum 1_K 1_K^T - J: colouring "
          f"{is_colouring(Z, E)}, PSD {ok}, rank {r};  hence d <= {n - r} for every realization")


def d19_counts():
    """Proposition 72: in dimension 19 (N = 30) the 18 eigenvalues of S satisfy sum s = 27 and
    sum s (s - 3/2)^2 = 3/4. Minimal cost of k eigenvalues <= 1 (concave on [0,1], convex on [1, oo))."""
    f = lambda s: s * (s - 1.5) ** 2
    for k in (1, 2, 3, 4):
        T = np.linspace(0, k, 200001)
        fl = np.minimum(np.floor(T), k - 1)
        cost = fl * f(1.0) + f(T - fl) + (18 - k) * f((27 - T) / (18 - k))
        print(f"   k = {k} eigenvalues <= 1: minimal sum s(s-3/2)^2 = {cost.min():.4f}"
              f" {'<= 3/4 possible' if cost.min() <= 0.75 else '> 3/4: impossible'}")


if __name__ == "__main__":
    for name, f in GRAPHS:
        analyse(name, f())
    exact_checks()
    print("\nDimension 19 (Proposition 72):")
    d19_counts()
