"""Optional coordinate search for dual corrections. Only the integer replay decides success."""

import ctypes
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy import sparse

from joint_five_polish import rays
from joint_intervals import Bounds
from joint_solve import arrays, info, select_equations


def _compile(directory):
    source = Path(__file__).with_suffix(".cpp")
    output = Path(directory) / "cycles.so"
    subprocess.run(
        ["c++", "-std=c++17", "-O3", "-shared", "-fPIC", str(source), "-o", str(output)],
        check=True,
    )
    cycles = ctypes.CDLL(str(output)).cycles
    integer = ctypes.c_int
    index = np.ctypeslib.ndpointer(np.int32, ndim=1, flags="C_CONTIGUOUS")
    vector = np.ctypeslib.ndpointer(np.float64, ndim=1, flags="C_CONTIGUOUS")
    cycles.argtypes = [integer] * 3 + [vector, index, index] + [vector] * 7 + [integer] * 2
    cycles.restype = None
    return cycles


def _adjust(A, ne, yp, r, bounds, x, sweeps):
    """Minimize the box upper bound of r + A.T @ y, keeping our best unsmoothed value.

    Each smoothing step uses max_z (r+A.T@y).T@z - sum_j (z_j-ref_j)^2/(2*h_j)
    on the box, with the constant coordinate fixed. Increasing h removes the penalty.
    A correction to an existing scalar multiplier can be negative down to minus that
    multiplier. New squared-norm coefficients must stay nonnegative.
    """
    A.sum_duplicates()
    A.eliminate_zeros()
    A.sort_indices()
    A.check_format(full_check=True)
    if A.indices.dtype != np.int32 or A.indptr.dtype != np.int32:
        raise ValueError("the quick proposal requires 32-bit sparse indices")
    m, n = A.shape
    if r.shape != (n,) or x.shape != (n,) or bounds.shape != (n, 2):
        raise ValueError("inconsistent proposal lengths")
    lo, hi = bounds.T.copy()
    ref = np.clip(x, lo, hi)
    widths = np.maximum(1e-10, (hi - lo) / 2)
    widths[0] = 0
    alpha = 1.2e-6 / max(1e-14, max(abs(r[1:])))
    floor = np.zeros(m)
    floor[ne : ne + len(yp)] = -alpha * yp
    y = np.zeros(m)
    r = r * alpha

    def upper():
        return np.maximum(r * lo, r * hi).sum() / alpha

    best, correction = upper(), y.copy()
    with TemporaryDirectory() as directory:
        cycles = _compile(directory)
        for k in range(12, 23):
            h = widths**2 * 10 ** (k / 2)
            cycles(
                n, m, ne, A.data, A.indptr, A.indices, y, floor, r, lo, hi, ref, h, sweeps, 40 * k
            )
            score = upper()
            if score < best:
                best, correction = score, y.copy()
            info("coordinate polish", k, score, best)
            if best < -1e-12:
                break
    return correction / alpha


def quick_polish(s, dual, *, intervals=False, pairs=True, sweeps=48):
    E, P, G, sizes, diag, offsets = arrays(s)
    ye, yp, yb = (dual[k] for k in ("ye", "yp", "yb"))
    for m, off in zip(sizes, offsets):
        slot = np.tril_indices(m)
        piece = yb[off : off + m * (m + 1) // 2]
        if not piece.any():
            continue
        block = np.zeros((m, m))
        block[slot] = piece
        block[slot[1], slot[0]] = piece
        vals, W = np.linalg.eigh(block)
        piece[:] = ((W * np.maximum(0, vals)) @ W.T)[slot]

    mult = np.where(diag, 1.0, 2.0)
    sel = np.sort(select_equations(s.eq))
    T = rays(s, G, sizes, diag, offsets) if pairs else sparse.csr_matrix((0, G.shape[0]))
    A = sparse.vstack([E[sel], P, G[diag], T @ G], format="csr")
    r = E.T @ ye + P.T @ yp + G.T @ (mult * yb)
    if intervals:
        b = Bounds(s)
        b.refine(4)
        bounds = np.array([(lo / b.D, hi / b.D) for lo, hi in zip(b.lo, b.hi)])
    else:
        bounds = np.tile([-10.0, 10.0], (len(s.ids), 1))
        bounds[0] = 1
    correction = _adjust(A, len(sel), yp, r, bounds, dual["x"], sweeps)
    ye[sel] += correction[: len(sel)]
    v = correction[len(sel) :]
    yp[:] = np.maximum(0, yp + v[: len(yp)])
    end = len(yp) + diag.sum()
    yb[diag] += np.maximum(0, v[len(yp) : end])
    yb += (T.T @ np.maximum(0, v[end:])) / mult
