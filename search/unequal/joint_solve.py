"""Optional proposal of integer certificates for joint_cert. Only verification decides success."""

import argparse
import time
import gzip
import json
from pathlib import Path
from array import array
import numpy as np
from scipy import sparse
import clarabel as cl
from joint_cert import test
from generate_projections import select_equations
from verify import residual, verify

start = time.time()


def info(*args):
    print(int(time.time() - start), *args, flush=True)


def matrix(rows, n):
    data, idx, indptr = array("d"), array("i"), array("q", [0])
    for row in rows:
        for i, v in row.items():
            if v:
                idx.append(i)
                data.append(v)
        indptr.append(len(idx))
    A = sparse.csr_matrix((data, idx, indptr), shape=(len(indptr) - 1, n))
    A.sort_indices()
    return A


def arrays(s):
    n = len(s.ids)
    E = matrix(s.eq, n)
    P = matrix(s.pos, n)
    G = matrix((b[i][j] for b in s.blocks for j in range(len(b)) for i in range(j + 1)), n)
    sizes = np.asarray([len(b) for b in s.blocks])
    diag = np.zeros(G.shape[0], bool)
    offsets = np.cumsum(sizes * (sizes + 1) // 2) - sizes * (sizes + 1) // 2
    for j, off in zip(sizes, offsets):
        idx = np.arange(1, j + 1)
        diag[off + idx * (idx + 1) // 2 - 1] = True
    return E, P, G, sizes, diag, offsets


def solve(
    s, q, eps=1e-8, method="faer", reg=1e-8, threads=1, maxiter=100, *, shift=False, seconds=None,
    chordal=True
):
    E, P, G, sizes, diag, offsets = arrays(s)
    n = len(s.ids)
    info("matrices", n, E.shape, P.shape, G.shape, max(sizes), E.nnz + P.nnz + G.nnz)
    keep = np.sort(select_equations(s.eq))
    info("kept", len(keep))

    def mx(a):
        return np.maximum(1, abs(a).max(axis=1).toarray().ravel())

    eg = 1 / mx(E)[keep]
    pp = 1 / mx(P)
    gb = 1 / np.maximum(1, np.maximum.reduceat(mx(G), offsets) / 16)
    gg = np.repeat(gb, sizes * (sizes + 1) // 2)
    hh = np.where(diag, 1.0, 2**0.5) * gg
    A = sparse.vstack(
        [sparse.diags(eg) @ E[keep], -sparse.diags(pp) @ P, -sparse.diags(hh) @ G], format="csc"
    )
    A.eliminate_zeros()
    rhs = -A[:, [0]].toarray().ravel()
    K = A[:, 1:]
    ne, nn = len(keep), P.shape[0]
    if shift:
        relax = np.concatenate([np.zeros(ne), pp, diag * gg])
        K = sparse.hstack([K, sparse.csc_matrix(-relax[:, None])], format="csc")
    if eps:
        rhs[ne : ne + nn] += eps
        rhs[ne + nn :] += eps * diag * gg
    c = np.zeros(K.shape[1])
    for j, v in q.items():
        assert j > 0
        c[j - 1] = -v
    if shift:
        c[-1] = 1
    cones = [cl.ZeroConeT(ne), cl.NonnegativeConeT(nn)] + [
        cl.PSDTriangleConeT(int(k)) for k in sizes
    ]
    opts = cl.DefaultSettings()
    opts.direct_solve_method = method
    opts.chordal_decomposition_enable = chordal
    opts.max_threads = threads
    opts.static_regularization_constant = reg
    opts.dynamic_regularization_delta = 20 * reg
    opts.max_step_fraction = 0.96
    opts.iterative_refinement_stop_ratio = 1.1
    opts.iterative_refinement_max_iter = 25
    opts.tol_gap_abs = opts.tol_feas = 1e-10
    opts.max_iter = maxiter
    if seconds is not None:
        if not np.isfinite(seconds) or seconds <= 0:
            raise ValueError("the SDP time limit must be finite and positive")
        opts.time_limit = float(seconds)
    solver = cl.DefaultSolver(sparse.csc_matrix((len(c), len(c))), c, K, rhs, cones, opts)
    info("cost", solver.get_info().linsolver)
    res = solver.solve()
    info(res.status, res.obj_val, res.obj_val_dual, res.r_prim, res.r_dual)
    x = np.array([1.0, *res.x[: n - 1]])
    z = np.asarray(res.z)
    ye = np.zeros(E.shape[0])
    ye[keep] = -eg * z[:ne]
    yp = np.maximum(0, z[ne : ne + nn]) * pp
    yb = z[ne + nn :] * gg / np.where(diag, 1.0, 2**0.5)
    r = E.T @ ye + P.T @ yp + G.T @ (np.where(diag, 1.0, 2.0) * yb)
    info("residual", r[0], abs(r[1:] + (-c[: n - 1])).sum(), min(P @ x), abs(E @ x).max())
    return dict(x=x, ye=ye, yp=yp, yb=yb)


def polish(s, q, dual):
    """Project dual matrices, then improve the residual with a linear program."""
    E, P, G, sizes, diag, offsets = arrays(s)
    ye, yp, yb = (dual[k] for k in ("ye", "yp", "yb"))
    worst = 0
    for m, off in zip(sizes, offsets):
        Y = np.zeros((m, m))
        index = np.tril_indices(m)
        part = yb[off : off + m * (m + 1) // 2]
        Y[index] = part
        Y[index[1], index[0]] = part
        vals, W = np.linalg.eigh(Y)
        worst = min(worst, vals[0])
        part[:] = ((W * np.maximum(0, vals)) @ W.T)[index]
    print("PSD", worst)
    sel = np.sort(select_equations(s.eq))
    n = len(s.ids)
    keep = np.flatnonzero(diag)
    D = G[keep].tocsr()

    def w(A):
        return 1 / np.maximum(1, abs(A).max(axis=1).toarray().ravel())

    r = E.T @ ye + P.T @ yp + G.T @ (np.where(diag, 1.0, 2.0) * yb)
    for j, u in q.items():
        r[j] += u
    w1, w2, w3 = w(E[sel]), w(P), w(D)
    A = sparse.vstack(
        [
            sparse.csr_matrix(([1.0], ([0], [0])), shape=(1, n)),
            sparse.diags(w1) @ E[sel],
            -sparse.diags(w2) @ P,
            -sparse.diags(w3) @ D,
            sparse.eye(n, format="csr")[1:],
            -sparse.eye(n, format="csr")[1:],
        ],
        format="csc",
    )
    b = np.zeros(A.shape[0])
    b[0] = 1
    b[-2 * (n - 1) :] = 10
    scale = 1 / max(1e-16, max(abs(r[1:])))
    r[0] = 0
    opts = cl.DefaultSettings()
    opts.max_threads = 1
    opts.verbose = False
    opts.direct_solve_method = "faer"
    opts.tol_gap_abs = 1e-5
    opts.tol_feas = 1e-8
    res = cl.DefaultSolver(
        sparse.csc_matrix((n, n)),
        -scale * r,
        A,
        b,
        [cl.ZeroConeT(1 + len(sel)), cl.NonnegativeConeT(A.shape[0] - 1 - len(sel))],
        opts,
    ).solve()
    info("polish", res.status, res.obj_val / scale)
    z = np.array(res.z) / scale
    i = 1
    ye[sel] -= w1 * z[i : i + len(sel)]
    i += len(sel)
    yp += w2 * np.maximum(0, z[i : i + len(yp)])
    i += len(yp)
    yb[keep] += w3 * np.maximum(0, z[i : i + len(keep)])


def round_dual(system, dual, D, *, target):
    """Integer triangular factors and row multipliers, optionally with one final target."""
    ye, yp, yb = (dual[k] for k in ("ye", "yp", "yb"))
    eq = [round(float(v) * D**2) for v in ye]
    pos = [round(float(max(0, v)) * D**2) for v in yp] + ([D**2] if target else [])
    factors = []
    off = 0
    for b in system.blocks:
        n = len(b)
        index = np.tril_indices(n)
        y = np.zeros((n, n))
        part = yb[off : off + n * (n + 1) // 2]
        off += len(part)
        y[index] = part
        y[index[1], index[0]] = part
        vals, V = np.linalg.eigh(y)
        _, r = np.linalg.qr((V * np.sqrt(np.maximum(0, vals))).T)
        factors.append([[round(float(x) * D) for x in line[: j + 1]] for j, line in enumerate(r.T)])
    assert off == len(yb)
    cert = dict(equalities=eq, nonnegative=pos, factors=factors)
    if hasattr(system, "unit_cols"):
        # The last scalar tests before any target are pairs (1-x,1+x). Cancel
        # these residual coordinates exactly after rounding the Gram factors.
        _, r = residual(system, cert)
        first = len(pos) - int(target) - 2 * len(system.unit_cols)
        for k, j in enumerate(system.unit_cols):
            t = r.get(j, 0)
            pos[first + 2 * k + int(t < 0)] += abs(t)
    return cert


def convert(system, dual):
    D = 10**12
    cert = round_dual(system, dual, D, target=True)
    c, r = residual(system, cert)
    print("constant,error", c / D**2, 10 * sum(map(abs, r.values())) / D**2)
    verify(system, cert)
    return cert


def run():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("case")
    ap.add_argument("--out", type=Path, help="new gzip file to write after verification")
    ap.add_argument("--load", type=Path, help="reuse a raw .npz containing numerical dual vectors")
    ap.add_argument(
        "--save", type=Path, help="new file for raw numerical iterates before polishing"
    )
    ap.add_argument("--eps", default=1e-8, type=float)
    ap.add_argument("--maxiter", default=100, type=int)
    args = ap.parse_args()
    s = test(args.case)
    row = s.pos.pop()
    q = {i: w for i, w in row.items() if i}
    extra = []
    if hasattr(s, "unit_cols"):
        n = 2 * len(s.unit_cols)
        extra = s.pos[-n:]
        del s.pos[-n:]
    if args.load:
        with np.load(args.load, allow_pickle=False) as data:
            dual = dict(data)
    else:
        dual = solve(s, q, args.eps, maxiter=args.maxiter)
    if args.save:
        with args.save.open("xb") as f:
            np.savez(f, **dual)
    polish(s, q, dual)
    if extra:
        s.pos.extend(extra)
        dual["yp"] = np.pad(dual["yp"], (0, len(extra)))
    s.pos.append(row)
    ans = convert(s, dual)
    if args.out:
        with args.out.open("xb") as f:
            f.write(gzip.compress(json.dumps(ans, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    run()
