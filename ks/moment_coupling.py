"""A multi-neighbourhood moment relaxation for four-basis skeletons (RESULTS.md Section 3.16).

For four orthonormal bases with rank-one projectors P_x, take the vectors
    v_x = |x>  (all rays)   and   u_(w;x) = P_x |w>  (w in basis 3, x a neighbour of w).
Their Gram matrix M is positive semidefinite. Its entries are the "path" moments
    <z|w>,  <z|P_x|w>,  <w|P_x P_y|w'>,
which vanish as soon as two consecutive rays are orthogonal, and satisfy the linear completeness relations
    sum_{x in B_k} <z|P_x|w> = <z|w>,      sum_{x in B_k} <w|P_x P_y|w'> = <w|P_y|w'>.
The principal blocks with w = w' are the local theta tests; the blocks with w != w' couple different neighbourhoods.
If no PSD matrix with this zero pattern satisfies the relations, the skeleton has no realization.

The relaxation is convex, so it may be averaged over the automorphisms Z_p x| H of a Cayley skeleton. Fourier
transform over Z_p then leaves (4 + 3|S|) x (4 + 3|S|) blocks, one per H-orbit of characters.

The program maximises lam with M(t) - lam*I >= 0 for all blocks. Completeness makes M singular, so lam <= 0 always:
lam = 0 (to solver accuracy) means the relaxation is feasible (inconclusive), lam < 0 means no realization.

usage: python3 ks/moment_coupling.py test        exact four-MUB control in dimension 5 (complete skeleton)
       python3 ks/moment_coupling.py FILE.json   a multiplier candidate of Sections 3.12-3.13
"""
import json
import sys
import time

import cvxpy as cp
import numpy as np
import scipy.sparse as sp


class Skeleton:
    def __init__(self, p, S, Hs):
        self.p, self.Hs = p, Hs
        self.S = {}
        for (k, l), s in S.items():
            self.S[(k, l)] = set(x % p for x in s)
            self.S[(l, k)] = set((-x) % p for x in s)
        self.var, self.selfconj = {}, []

    def adj(self, x, y):
        return x[0] != y[0] and (y[1] - x[1]) % self.p in self.S[(x[0], y[0])]

    def nbrs(self, x, k):
        return [(k, (x[1] + s) % self.p) for s in sorted(self.S[(x[0], k)])]

    def reduce(self, path):
        """Path of rays -> None (zero), () (constant 1) or the reduced path."""
        out = [path[0]]
        for r in path[1:]:
            if r == out[-1]:
                continue
            if not self.adj(out[-1], r):
                return None
            out.append(r)
        return () if len(out) == 1 else tuple(out)

    def canon(self, path):
        best = None
        ks = tuple(r[0] for r in path)
        g0 = path[0][1]
        for h in self.Hs:
            key = (ks, tuple(h * (r[1] - g0) % self.p for r in path))
            if best is None or key < best:
                best = key
        return best

    def mono(self, path):
        """-> None, 'one', or (variable index, conjugated?)."""
        path = self.reduce(path)
        if path is None:
            return None
        if path == ():
            return "one"
        a, b = self.canon(path), self.canon(path[::-1])
        key = min(a, b)
        if key not in self.var:
            self.var[key] = len(self.var)
            self.selfconj.append(a == b)
        return self.var[key], (a != key)


def build(sk, chars):
    """Blocks M(t) as (A, B, c): vec M = A x + B conj(x) + c; and the completeness rows."""
    p = sk.p
    w0 = (3, 0)
    types = [("v", k, 0) for k in range(4)] + [("u", k, s) for k in range(3) for s in sorted(sk.S[(3, k)])]
    n = len(types)

    def bra(tp, d):
        if tp[0] == "v":
            return [(tp[1], d)]
        return [(3, d), (tp[1], (d + tp[2]) % p)]

    entries = []                                              # (i, j, delta, mono)
    for i in range(n):
        bi = bra(types[i], 0)
        for j in range(n):
            for d in range(p):
                m = sk.mono(bi + bra(types[j], d)[::-1])
                if m is not None:
                    entries.append((i, j, d, m))
    rows = []                                                 # completeness: list of (dict var->(coef, conj), const)
    rays = [(k, g) for k in range(4) for g in range(p)]

    def add(terms, rhs):
        row, const = {}, 0.0
        for m, sgn in [(t, 1.0) for t in terms] + [(rhs, -1.0)]:
            if m is None:
                continue
            if m == "one":
                const += sgn
            else:
                row[m] = row.get(m, 0.0) + sgn
        if row or abs(const) > 0:
            rows.append((tuple(sorted(row.items())), const))
    for z in rays:                                            # C1
        for k in range(3):
            add([sk.mono([z, x, w0]) for x in sk.nbrs(w0, k)], sk.mono([z, w0]))
    for d in range(p):                                        # C2
        w1 = (3, d)
        for l in range(3):
            for y in sk.nbrs(w1, l):
                for k in range(3):
                    if k != l:
                        add([sk.mono([w0, x, y, w1]) for x in sk.nbrs(w0, k)], sk.mono([w0, y, w1]))
    rows = sorted(set(rows))
    nv = len(sk.var)
    blocks = []
    om = np.exp(2j * np.pi / p)
    for t in chars:
        A, B, c = {}, {}, np.zeros(n * n, dtype=complex)
        for i, j, d, m in entries:
            ph = om ** (t * d % p)
            if m == "one":
                c[i * n + j] += ph
            else:
                v, cj = m
                if sk.selfconj[v]:                            # real variable: (x + conj x)/2
                    A[(i * n + j, v)] = A.get((i * n + j, v), 0) + ph / 2
                    B[(i * n + j, v)] = B.get((i * n + j, v), 0) + ph / 2
                else:
                    tgt = B if cj else A
                    tgt[(i * n + j, v)] = tgt.get((i * n + j, v), 0) + ph
        mk = lambda D: sp.csr_matrix((list(D.values()), ([k[0] for k in D], [k[1] for k in D])), shape=(n * n, nv))
        blocks.append((mk(A), mk(B), c))
    return n, nv, blocks, rows


def row_matrices(sk, rows, nv):
    A, B, c = sp.lil_matrix((len(rows), nv), dtype=complex), sp.lil_matrix((len(rows), nv), dtype=complex), []
    for r, (terms, const) in enumerate(rows):
        for (v, cj), coef in terms:
            if sk.selfconj[v]:
                A[r, v] += coef / 2
                B[r, v] += coef / 2
            elif cj:
                B[r, v] += coef
            else:
                A[r, v] += coef
        c.append(const)
    return A.tocsr(), B.tocsr(), np.array(c)


def solve(sk, chars, label):
    t0 = time.time()
    n, nv, blocks, rows = build(sk, chars)
    RA, RB, rc = row_matrices(sk, rows, nv)
    print(f"{label}: block size {n}, {len(chars)} blocks, {nv} orbit variables, {len(rows)} completeness rows"
          f" (built in {time.time() - t0:.0f}s)", flush=True)
    x = cp.Variable(nv, complex=True)
    lam = cp.Variable()
    cons = [RA @ x + RB @ cp.conj(x) + rc == 0, lam <= 1]
    for A, B, c in blocks:
        X = cp.Variable((n, n), hermitian=True)
        cons += [cp.reshape(X, (n * n,), order="C") == A @ x + B @ cp.conj(x) + c, X - lam * np.eye(n) >> 0]
    pr = cp.Problem(cp.Maximize(lam), cons)
    pr.solve(solver="CLARABEL", max_iter=300)
    print(f"{label}: status {pr.status}, max lambda = {lam.value:.3e}  ({time.time() - t0:.0f}s)", flush=True)
    return lam.value, x.value


def solve_real(sk, chars, label):
    """Lighter solver for skeletons with -1 in H. Conjugating a realization conjugates its moments, so the orbit
    variables may be taken real; M(t) then commutes with (s -> -s) composed with conjugation and becomes real
    symmetric in an adapted basis. Solved with Clarabel directly (no cvxpy)."""
    import clarabel
    t0 = time.time()
    p = sk.p
    assert (p - 1) in sk.Hs
    n, nv, blocks, rows = build(sk, chars)
    types = [("v", k, 0) for k in range(4)] + [("u", k, s) for k in range(3) for s in sorted(sk.S[(3, k)])]
    idx = {tp: i for i, tp in enumerate(types)}
    U = sp.lil_matrix((n, n), dtype=complex)
    col = 0
    for i, tp in enumerate(types):
        j = idx[(tp[0], tp[1], (-tp[2]) % p)]
        if j == i:
            U[i, col] = 1; col += 1
        elif j > i:
            U[i, col] = U[j, col] = 2 ** -0.5; col += 1
            U[i, col] = 1j * 2 ** -0.5; U[j, col] = -1j * 2 ** -0.5; col += 1
    U = U.tocsr()
    K = sp.kron(U.conj().T, U.T, format="csr")               # row-major vec(U^H M U) = (U^H kron U^T) vec(M)
    tri = [(i, j) for j in range(n) for i in range(j + 1)]   # Clarabel: upper triangle, column by column
    sel = np.array([i * n + j for i, j in tri])
    scale = np.array([1.0 if i == j else 2 ** 0.5 for i, j in tri])
    RA, RB, rc = row_matrices(sk, rows, nv)
    R = (RA + RB).real.toarray()
    Uq, Sq, Vq = np.linalg.svd(R, full_matrices=False)       # drop redundant completeness rows
    rk = int((Sq > 1e-9 * Sq[0]).sum())
    rhs = Uq[:, :rk].T @ (-rc.real)
    print(f"{label}: completeness rank {rk} of {R.shape[0]}, inconsistency {np.abs(R @ np.linalg.lstsq(R, -rc.real, rcond=None)[0] + rc.real).max():.1e}", flush=True)
    R = sp.csr_matrix(Sq[:rk, None] * Vq[:rk])
    Arows, brows, cones = [sp.hstack([R, sp.csr_matrix((rk, 1))])], [rhs], [clarabel.ZeroConeT(rk)]
    # completeness forces sum_x u_(w;x) = v_w for each basis k: three null vectors of every block.
    # Adding their projector to M makes "M >= lam on the complement" a well-posed, possibly strictly feasible problem.
    Z = np.zeros((n, 3))
    for k in range(3):
        Z[idx[("v", 3, 0)], k] = -1
        for sx in sk.S[(3, k)]:
            Z[idx[("u", k, sx)], k] = 1
    Zr = U.conj().T @ Z
    assert np.abs(Zr.imag).max() < 1e-12
    Zn = np.linalg.qr(Zr.real)[0]
    addc = (Zn @ Zn.T).reshape(-1)
    Arows.append(sp.csr_matrix(([1.0], ([0], [nv])), shape=(1, nv + 1))); brows.append(np.array([1.0]))
    cones.append(clarabel.NonnegativeConeT(1))
    worst = 0.0
    for A, B, c in blocks:
        C = (K @ (A + B)).tocsr()[sel]
        c2 = (K @ c + addc)[sel]
        worst = max(worst, abs(C.imag).max() if C.nnz else 0, np.abs(c2.imag).max())
        D = sp.diags(scale)
        lamcol = sp.csr_matrix(np.array([1.0 if i == j else 0.0 for i, j in tri])[:, None])
        Arows.append(sp.hstack([-(D @ C.real), lamcol])); brows.append(scale * c2.real)
        cones.append(clarabel.PSDTriangleConeT(n))
    Amat = sp.vstack(Arows, format="csc"); b = np.concatenate(brows)
    q = np.zeros(nv + 1); q[nv] = -1.0
    st = clarabel.DefaultSettings(); st.verbose = False; st.max_iter = 500
    sol = clarabel.DefaultSolver(sp.csc_matrix((nv + 1, nv + 1)), q, Amat, b, cones, st).solve()
    lam = sol.x[nv]
    print(f"{label}: block size {n}, {len(chars)} real blocks, {nv} real orbit variables, {R.shape[0]} completeness rows;"
          f" imaginary defect of the real form {worst:.1e}", flush=True)
    print(f"{label}: status {sol.status}, max lambda = {lam:.3e}  ({time.time() - t0:.0f}s)", flush=True)
    return lam, np.array(sol.x[:nv])


def mub_test(p=5):
    """Four mutually unbiased bases in C^p, covariant under the shift X: every constraint must hold exactly."""
    om = np.exp(2j * np.pi / p)
    X = np.roll(np.eye(p), 1, axis=0)
    Z = np.diag(om ** np.arange(p))
    vec = {}
    for k in range(4):
        w, V = np.linalg.eig(Z @ np.linalg.matrix_power(X, k + 1))
        v0 = V[:, 0] / np.linalg.norm(V[:, 0])
        for g in range(p):
            vec[(k, g)] = np.linalg.matrix_power(X, g) @ v0
    full = list(range(p))
    sk = Skeleton(p, {(k, l): full for k in range(4) for l in range(k + 1, 4)}, [1])
    n, nv, blocks, rows = build(sk, list(range(p)))
    val = np.zeros(nv, dtype=complex)
    seen = np.zeros(nv, dtype=bool)
    worst = 0.0
    inv = {i: key for key, i in sk.var.items()}
    for i in range(nv):                                       # value of each orbit variable from the actual vectors
        ks, gs = inv[i]
        path = list(zip(ks, gs))
        val[i] = np.prod([np.vdot(vec[a], vec[b]) for a, b in zip(path, path[1:])])
    for shift in range(1, p):                                 # translation invariance of the true moments
        for i in range(nv):
            ks, gs = inv[i]
            path = [(k, (g + shift) % p) for k, g in zip(ks, gs)]
            worst = max(worst, abs(val[i] - np.prod([np.vdot(vec[a], vec[b]) for a, b in zip(path, path[1:])])))
    RA, RB, rc = row_matrices(sk, rows, nv)
    res = np.abs(RA @ val + RB @ val.conj() + rc).max()
    mins = []
    for A, B, c in blocks:
        M = (A @ val + B @ val.conj() + c).reshape(n, n)
        mins.append(np.linalg.eigvalsh((M + M.conj().T) / 2).min())
        worst = max(worst, np.abs(M - M.conj().T).max())
    print(f"MUB control p = {p}: {nv} variables, {len(rows)} rows; completeness residual {res:.1e}; "
          f"invariance/Hermiticity defect {worst:.1e}; smallest block eigenvalue {min(mins):.1e}")
    solve(sk, list(range(p)), f"MUB control p = {p} (SDP)")


if __name__ == "__main__":
    if sys.argv[1] == "test":
        mub_test()
    else:
        d = json.load(open(sys.argv[1]))
        p, e = d["p"], d["e"]
        g = next(a for a in range(2, p) if len({pow(a, i, p) for i in range(p - 1)}) == p - 1)
        Hs = sorted({pow(g, e * i, p) for i in range((p - 1) // e)})
        sk = Skeleton(p, {(int(k[0]), int(k[1])): s for k, s in d["sets"].items()}, Hs)
        lam, x = solve_real(sk, [0] + [pow(g, j, p) for j in range(e)], f"p = {p}, e = {e}")
