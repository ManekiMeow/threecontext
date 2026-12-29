"""Small helpers for the twoten direction (round 3).  Imports the test realizations of search/pair_intersection.py."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
sys.path.insert(0, '/home/user/threecontext/search')
from pair_intersection import h33, blowup, certified, pair_blocks, Real  # noqa: E402


def all_examples():
    return [h33(), blowup("point-C"), blowup("point-B"), blowup("B-C"),
            certified("10_11_29"), certified("11_11_16"), certified("11_11_14")]


def gram(R):
    return R.V.conj().T @ R.V


def adjacency(R, tol=1e-9):
    G = gram(R); A = (np.abs(G) > tol).astype(int); np.fill_diagonal(A, 0); return A


def validate(R, tol=1e-8):
    """Return a dict of errors for: unit vectors, orthonormal contexts, context sums of c, triangle-freeness,
    Lemma 1.1, rank (dimension)."""
    G = gram(R); n = R.n; A = adjacency(R)
    out = {}
    out['unit'] = np.abs(np.diag(G) - 1).max()
    oc = 0
    for I in R.I:
        oc = max(oc, np.abs(G[np.ix_(I, I)] - np.eye(len(I))).max())
    out['ctx_orthonormal'] = oc
    out['ctx_sums'] = max(abs(R.c[I].sum() - 1) for I in R.I)
    # triangles: any a,b,c in distinct contexts pairwise adjacent
    tri = 0
    I0, I1, I2 = R.I
    for a in I0:
        for b in I1:
            if not A[a, b]: continue
            tri += int((A[a, I2] * A[b, I2]).sum())
    out['triangles'] = tri
    out['lemma11'] = max(abs(np.linalg.norm(R.E @ R.V[:, x]) ** 2 - (1 - 9 * R.c[x]) / 4) for x in range(n))
    sv = np.linalg.svd(R.V, compute_uv=False); out['dim'] = int((sv > 1e-7 * sv.max()).sum())
    out['sizes'] = tuple(len(I) for I in R.I)
    out['min_c'] = R.c.min()
    return out


def split(R, u, a=0.6, b=0.8j, name=None):
    """Vertex split (twin) of event u: g_u -> a g_u + b e, new event -conj(b) g_u + conj(a) e, e a new dimension."""
    V = np.vstack([R.V, np.zeros((1, R.n), dtype=complex)]); e = np.zeros(R.D + 1, dtype=complex); e[-1] = 1
    gu = V[:, u].copy()
    V[:, u] = a * gu + b * e
    new = -np.conj(b) * gu + np.conj(a) * e
    V = np.hstack([V, new[:, None]]); ctx = list(R.ctx) + [R.ctx[u]]
    return Real(V, ctx, name or (R.name + " split %d" % u))
