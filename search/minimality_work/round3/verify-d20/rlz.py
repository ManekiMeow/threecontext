"""Test realizations for the round-3 referee (verify-d20).

Imports the repository's realizations (pair_intersection.py) and builds further ones:
  * blow(R, u, v, a, c): edge blow-up (Proposition 1.10) of an edge u~v of a realization R with complex coefficients
    a (for u) and c (for v); |a| < 1, |c| < 1, the second coefficient is sqrt(1-|a|^2) times a phase.
  * degenerate(R, u, k): split event u into two twins with a new direction e and add e to context k != ctx(u)
    (e has probability 0) -- Proposition 1.7's degenerate construction.
All realizations are pair_intersection.Real objects (V: d x n, columns = events, ctx, psi, c, Pi, P, E).
"""
import os, sys, itertools
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search')
import numpy as np
from pair_intersection import h33, blowup, certified, Real, pair_blocks


def fix_phases(R):
    """pair_intersection.Real multiplies g_x by conj(<g_x|psi>/|.|), which makes <g_x|psi> real only for real
    realizations.  Rephase correctly: g_x -> g_x * <g_x|psi>/|<g_x|psi>|, so that <g_x|psi> = sqrt(c_x) >= 0."""
    ov = R.V.conj().T @ R.psi
    ph = np.where(np.abs(ov) > 1e-14, ov / np.where(np.abs(ov) > 1e-14, np.abs(ov), 1), 1)
    R.V = R.V * ph[None, :]
    return R


def edges_between(R, k, l, tol=1e-9):
    G = R.V.conj().T @ R.V
    return [(u, v) for u in R.I[k] for v in R.I[l] if abs(G[u, v]) > tol]


def blow(R, u, v, a=0.6, c=0.8, ph=(1.0, 1.0), name=None):
    V = R.V.copy(); D, n = V.shape
    V = np.vstack([V, np.zeros((1, n), dtype=complex)]); e = np.zeros(D + 1, dtype=complex); e[-1] = 1
    b = np.sqrt(1 - abs(a) ** 2) * ph[0]; d = np.sqrt(1 - abs(c) ** 2) * ph[1]
    gu, gv = V[:, u].copy(), V[:, v].copy()
    V[:, u] = a * gu + b * e; V[:, v] = c * gv + d * e
    new = np.column_stack([-np.conj(b) * gu + np.conj(a) * e, -np.conj(d) * gv + np.conj(c) * e])
    V = np.hstack([V, new]); ctx = list(R.ctx) + [R.ctx[u], R.ctx[v]]
    sizes = tuple(ctx.count(k) for k in range(3))
    return fix_phases(Real(V, ctx, name or ("blow(%s; %d-%d) %s" % (R.name, u, v, sizes))))


def degenerate(R, u, k, a=0.6, name=None):
    """split u into a g_u + b e, -b g_u + a e (same context) and add e to context k (probability 0)."""
    assert R.ctx[u] != k
    V = R.V.copy(); D, n = V.shape
    V = np.vstack([V, np.zeros((1, n), dtype=complex)]); e = np.zeros(D + 1, dtype=complex); e[-1] = 1
    b = np.sqrt(1 - a * a); gu = V[:, u].copy()
    V[:, u] = a * gu + b * e
    V = np.hstack([V, (-b * gu + a * e)[:, None], e[:, None]]); ctx = list(R.ctx) + [R.ctx[u], k]
    sizes = tuple(ctx.count(t) for t in range(3))
    return fix_phases(Real(V, ctx, name or ("degen(%s; split %d, e->%d) %s" % (R.name, u, k, sizes))))


def check_real(R, tol=1e-9):
    """sanity: contexts orthonormal, psi in each span, triangle-free non-orthogonality graph."""
    G = R.V.conj().T @ R.V; err = 0
    for I in R.I:
        err = max(err, np.abs(G[np.ix_(I, I)] - np.eye(len(I))).max())
        err = max(err, abs(np.linalg.norm(R.V[:, I].conj().T @ R.psi) - 1))
    adj = np.abs(G) > tol; np.fill_diagonal(adj, False)
    tri = 0
    for a in R.I[0]:
        for b in R.I[1]:
            if adj[a, b]:
                tri += int(np.sum(adj[a, R.I[2]] & adj[b, R.I[2]]))
    return err, tri


def extra_realizations(rng_seed=7):
    """a list of further realizations (double blow-ups, complex blow-ups, degenerate ones, blow-ups of certified)."""
    rng = np.random.default_rng(rng_seed)
    out = []
    H = h33()
    pc = blowup("point-C"); pb = blowup("point-B"); bc = blowup("B-C")
    # double point-C blow-up on a different point (A grows to 11)
    A = pc.I[0]; Cc = pc.I[2]
    E_AC = edges_between(pc, 0, 2)
    u0 = [u for (u, v) in E_AC if u != 0][0]; v0 = [v for (u, v) in E_AC if u == u0][0]
    out.append(blow(pc, u0, v0, 0.7, 0.55, name="double point-C (11,12,14)"))
    # point-C then point-B on another point: A = 11, B = 13, C = 13
    E_AB = edges_between(pc, 0, 1)
    u1 = [u for (u, v) in E_AB if u not in (0, u0)][0]; v1 = [v for (u, v) in E_AB if u == u1][0]
    out.append(blow(pc, u1, v1, 0.5, 0.45, name="point-C+point-B (11,13,13)"))
    # complex-coefficient blow-up of H33 (point-C)
    E_AC = edges_between(H, 0, 2); (u, v) = E_AC[3]
    out.append(blow(H, u, v, 0.3 + 0.4j, 0.2 - 0.5j, ph=(np.exp(0.7j), np.exp(-1.1j)), name="complex point-C (10,12,13)"))
    # degenerate: split a line of B, add e to C (zero-probability event in C)
    b0 = H.I[1][0]; out.append(degenerate(H, b0, 2, 0.6, name="degen split B-line, e in C (9,13,13)"))
    p0 = H.I[0][0]; out.append(degenerate(H, p0, 2, 0.8, name="degen split point, e in C (10,12,13)"))
    out.append(degenerate(H, p0, 1, 0.8, name="degen split point, e in B (10,13,12)"))
    # blow-ups of certified examples
    for tag in ["10_11_29", "11_11_16"]:
        Rc = certified(tag)
        k, l = (1, 2)
        E_kl = edges_between(Rc, k, l)
        (u, v) = E_kl[int(rng.integers(len(E_kl)))]
        out.append(blow(Rc, u, v, 0.6, 0.7, name="blow certified %s on ctx%d-ctx%d" % (tag, k, l)))
        E_kl = edges_between(Rc, 0, 1)
        (u, v) = E_kl[int(rng.integers(len(E_kl)))]
        out.append(blow(Rc, u, v, 0.6, 0.7, name="blow certified %s on ctx0-ctx1" % tag))
    return out


def split(R, u, a=0.6, name=None):
    """vertex split: replace g_u by twins a g_u + b e, -b g_u + a e (same context, new direction e, nothing else)."""
    V = R.V.copy(); D, n = V.shape
    V = np.vstack([V, np.zeros((1, n), dtype=complex)]); e = np.zeros(D + 1, dtype=complex); e[-1] = 1
    b = np.sqrt(1 - abs(a) ** 2); gu = V[:, u].copy()
    V[:, u] = a * gu + b * e
    V = np.hstack([V, (-b * gu + np.conj(a) * e)[:, None]]); ctx = list(R.ctx) + [R.ctx[u]]
    sizes = tuple(ctx.count(t) for t in range(3))
    return fix_phases(Real(V, ctx, name or ("split(%s; %d) %s" % (R.name, u, sizes))))


def split_realizations():
    H = h33(); out = []
    p0 = H.I[0][0]; p1 = H.I[0][4]; b0 = H.I[1][0]
    out.append(split(H, p0, 0.6, name="point split (10,12,12)"))
    out.append(split(H, b0, 0.7, name="line split (9,13,12)"))
    out.append(split(split(H, p0, 0.6), p1, 0.8, name="double point split (11,12,12)"))
    pc = blowup("point-C")
    out.append(split(pc, pc.I[1][3], 0.5, name="point-C + B-line split (10,13,13)"))
    return out


def base_realizations():
    return [h33(), blowup("point-C"), blowup("point-B"), blowup("B-C"),
            certified("10_11_29"), certified("11_11_16"), certified("11_11_14")]


if __name__ == "__main__":
    for R in base_realizations() + extra_realizations() + split_realizations():
        err, tri = check_real(R)
        print("%-50s d=%2d sizes %s  min c = %.3e  ortho/psi err %.1e  triangles %d" % (
            R.name, R.D, tuple(len(I) for I in R.I), R.c.min(), err, tri))
