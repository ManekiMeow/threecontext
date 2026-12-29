"""Checks for the pair-intersection theorem and its equality case (RESULTS.md 3.10, exclusions/13-pair-reduction.md).

For two contexts X, Y with |X| <= |Y| and k = dim(S_X ∩ S_Y), Theorem 3.53 says k <= |X| - 8, via the pair-slack
identity  Σ_j κ_j(1-κ_j)(1 - <m_j|Π_Z|m_j>) + Σ_j κ_j(1+κ_j)<p_j|Π_Z|p_j> + 2 tr(Π_Z P_cap) = σ := Σ_j κ_j(1-κ_j) - 2
(κ_j = cosines of the principal angles of S_X ⊖ (S_X∩S_Y) and S_Y ⊖ (S_X∩S_Y) in (0,1); p_j, m_j = normalised u_j ± v_j;
cap = (S_X∩S_Y) ⊖ ψ).  At equality there are 8 blocks with κ = 1/2, no X-sector, and Π_Z m_j = m_j, Π_Z p_j = 0,
Π_Z ⊥ cap.  For a 10-event context A and another context W the script also tests hypothesis (H) of Lemma 3.54:
Π_AΠ_WΠ_A = P + (Π_A - P - qq†)/4 with q ⊥ S_W, and E g_a ∈ Cq.

Realizations: H33, its three edge blow-ups (Proposition 1.10: contexts (10,12,13), (10,13,12), (9,13,13)), and the
three certified GHZ graphs of search/pair_examples (realized by factorising their certificate matrices).
    python3 search/pair_intersection.py
"""
import os, json, itertools
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))


def h33_gram():
    pts = list(itertools.product(range(3), repeat=2)); lines = []
    for v in [(1, 0), (0, 1), (1, 1), (1, 2)]:
        seen = set()
        for p in pts:
            L = frozenset(((p[0] + t * v[0]) % 3, (p[1] + t * v[1]) % 3) for t in range(3))
            if L not in seen: seen.add(L); lines.append((v, L))
    G = np.eye(33); ctx = [0] * 9 + [1] * 12 + [2] * 12
    for i, (v, L) in enumerate(lines):
        for a, p in enumerate(pts):
            if p in L:
                for off in (9, 21): G[a, off + i] = G[off + i, a] = 1 / np.sqrt(12)
        for j, (w, M) in enumerate(lines):
            if w == v and j != i: G[9 + i, 21 + j] = G[21 + j, 9 + i] = 0.5
    return G, np.array(ctx)


def vecs(G, tol=1e-9):
    w, U = np.linalg.eigh(G); k = w > tol * w.max(); return (U[:, k] * np.sqrt(w[k])).T


class Real:
    """A realization: columns of V are the events, ctx their contexts.  ψ is recovered as the fixed vector of
    Π_AΠ_BΠ_CΠ_BΠ_A, and events are rephased so that <ψ|g_x> >= 0."""

    def __init__(self, V, ctx, name):
        self.V, self.ctx, self.name = np.asarray(V, dtype=complex), np.asarray(ctx), name
        self.D, self.n = self.V.shape; self.I = [np.where(self.ctx == t)[0] for t in range(3)]
        Pi = [self.V[:, I] @ self.V[:, I].conj().T for I in self.I]
        M = Pi[0] @ Pi[1] @ Pi[2] @ Pi[1] @ Pi[0]; psi = np.linalg.eigh((M + M.conj().T) / 2)[1][:, -1]
        # ov_x = <g_x|ψ>; g_x -> (ov_x/|ov_x|) g_x makes <g_x|ψ> = |ov_x| (conj(ov_x/|ov_x|)·ov_x), also for complex events
        ov = self.V.conj().T @ psi; self.V = self.V * np.where(np.abs(ov) > 1e-14, ov / np.abs(ov), 1)[None, :]
        self.psi, self.c = psi, np.abs(self.V.conj().T @ psi) ** 2
        self.Pi = [self.V[:, I] @ self.V[:, I].conj().T for I in self.I]; self.P = np.outer(psi, psi.conj())
        self.E = sum(self.Pi) - 1.5 * np.eye(self.D) - 1.5 * self.P


def h33():
    G, ctx = h33_gram(); return Real(vecs(G), ctx, "H33 (9,12,12)")


def blowup(which):
    """Edge blow-up of Proposition 1.10: replace an edge (u,v) by a 2x2 rotation block in one new dimension."""
    G, ctx = h33_gram(); V = vecs(G); ctx = list(ctx); Gm = V.T @ V
    I1 = [i for i in range(33) if ctx[i] == 1]; I2 = [i for i in range(33) if ctx[i] == 2]
    if which == "point-C": u, v = 0, next(j for j in I2 if abs(Gm[0, j]) > 1e-9)
    elif which == "point-B": u, v = 0, next(j for j in I1 if abs(Gm[0, j]) > 1e-9)
    else: u, v = I1[0], next(j for j in I2 if abs(Gm[I1[0], j]) > 1e-9)
    D = V.shape[0]; V = np.vstack([V, np.zeros((1, 33))]); e = np.zeros(D + 1); e[-1] = 1
    gu, gv = V[:, u].copy(), V[:, v].copy()
    V[:, u], V[:, v] = 0.6 * gu + 0.8 * e, 0.8 * gv + 0.6 * e
    V = np.hstack([V, (-0.8 * gu + 0.6 * e)[:, None], (-0.6 * gv + 0.8 * e)[:, None]]); ctx += [ctx[u], ctx[v]]
    sizes = tuple(ctx.count(k) for k in range(3))
    return Real(V, ctx, "blow-up %s %s" % (which, sizes))


def certified(tag):
    d = json.load(open(os.path.join(HERE, "pair_examples", "ghz_%s.json" % tag))); n = len(d["adjacency"])
    B = np.zeros((n, n)); ctx = np.array(d["context"])
    for (i, j), v in zip(d["edges"], d["edge_values"]): B[i, j] = B[j, i] = float(Fraction(v))
    nb = [[j for j in range(n) if d["adjacency"][i][j] and ctx[j] == min(k for k in range(3) if k != ctx[i])] for i in range(n)]
    for i in range(n): B[i, i] = B[i, nb[i]].sum()
    s = np.sqrt(np.diag(B)); G = B / np.outer(s, s)
    return Real(vecs(G), ctx, "certified (%s)" % tag.replace("_", ","))


def proj_rank(M, tol=1e-7):
    sv = np.linalg.svd(M, compute_uv=False); return int((sv > tol * max(1, sv.max())).sum())


def pair_blocks(R, k, l, tol=1e-6):
    Ak, Al = R.Pi[k] - R.P, R.Pi[l] - R.P
    wk, Vk = np.linalg.eigh(Ak); Uk = Vk[:, wk > 0.5]; wl, Vl = np.linalg.eigh(Al); Ul = Vl[:, wl > 0.5]
    X, kap, Yh = np.linalg.svd(Uk.conj().T @ Ul); u = Uk @ X; v = Ul @ Yh.conj().T
    J = [j for j in range(len(kap)) if tol < kap[j] < 1 - tol]
    p = np.array([(u[:, j] + v[:, j]) / np.linalg.norm(u[:, j] + v[:, j]) for j in J]).T
    m = np.array([(u[:, j] - v[:, j]) / np.linalg.norm(u[:, j] - v[:, j]) for j in J]).T
    cap = np.array([u[:, j] for j in range(len(kap)) if kap[j] >= 1 - tol]).T.reshape(R.D, -1)
    secX = Uk.shape[1] - len(J) - cap.shape[1]
    return kap[J], p, m, cap, secX


def report(R):
    print("== %s, d = %d" % (R.name, R.D))
    print("   Lemma 1.1 max error %.1e" % max(abs(np.linalg.norm(R.E @ R.V[:, x]) ** 2 - (1 - 9 * R.c[x]) / 4) for x in range(R.n)))
    for (X, Y, Z) in [(0, 1, 2), (0, 2, 1), (1, 2, 0)]:
        if len(R.I[X]) > len(R.I[Y]): X, Y = Y, X
        k = len(R.I[X]) + len(R.I[Y]) - proj_rank(R.V[:, np.r_[R.I[X], R.I[Y]]])
        kap, p, m, cap, secX = pair_blocks(R, X, Y); sigma = (kap * (1 - kap)).sum() - 2; Pz = R.Pi[Z]
        lhs = ((kap * (1 - kap)) * (1 - np.einsum('ij,ik,kj->j', m.conj(), Pz, m).real)).sum() \
            + ((kap * (1 + kap)) * np.einsum('ij,ik,kj->j', p.conj(), Pz, p).real).sum() + 2 * np.trace(cap.conj().T @ Pz @ cap).real
        line = "   pair sizes (%d,%d), third %d: k = %d <= %d, blocks %d, X-sector %d, sigma = %.4f, slack identity error %.1e" % (
            len(R.I[X]), len(R.I[Y]), len(R.I[Z]), k, len(R.I[X]) - 8, len(kap), secX, sigma, abs(lhs - sigma))
        if k == len(R.I[X]) - 8:
            line += "\n      equality: max|κ-1/2| %.1e, max|1-<m|Π_Z|m>| %.1e, max<p|Π_Z|p> %.1e, tr(Π_Z P_cap) %.1e" % (
                np.abs(kap - 0.5).max(), np.abs(1 - np.einsum('ij,ik,kj->j', m.conj(), Pz, m).real).max(),
                np.einsum('ij,ik,kj->j', p.conj(), Pz, p).real.max(), np.trace(cap.conj().T @ Pz @ cap).real)
        # per-event form: Σκ(1-κ)|<m|g>|² = 2c + Σκ(1+κ)|<p|g>|² + 2||P_cap g||² for every g in Z
        err = max(abs((kap * (1 - kap) * np.abs(m.conj().T @ R.V[:, z]) ** 2).sum() - 2 * R.c[z]
                      - (kap * (1 + kap) * np.abs(p.conj().T @ R.V[:, z]) ** 2).sum() - 2 * np.linalg.norm(cap.conj().T @ R.V[:, z]) ** 2)
                  for z in R.I[Z])
        print(line + "\n      per-event slack identity max error %.1e" % err)
    for a in range(3):
        if len(R.I[a]) != 10: continue
        for w in range(3):
            if w == a: continue
            M = R.Pi[a] @ R.Pi[w] @ R.Pi[a]; ev = np.sort(np.linalg.eigvalsh((M + M.conj().T) / 2))[::-1][:10]
            q = np.linalg.eigh(R.Pi[a] @ (np.eye(R.D) - M) @ R.Pi[a])[1][:, -1]
            res = max(np.linalg.norm(R.E @ R.V[:, x] - q * np.vdot(q, R.E @ R.V[:, x])) for x in R.I[a])
            print("   (H) for A = %d-event context, W = %d-event context: spectrum of Π_AΠ_WΠ_A %s, |Π_W q| = %.1e, max|E g_a - <q|E g_a> q| = %.1e"
                  % (len(R.I[a]), len(R.I[w]), np.round(ev, 4), np.linalg.norm(R.Pi[w] @ q), res))


if __name__ == "__main__":
    for R in [h33(), blowup("point-C"), blowup("point-B"), blowup("B-C"), certified("10_11_29"), certified("11_11_16"), certified("11_11_14")]:
        report(R)
