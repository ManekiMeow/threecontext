"""Entry 3: numerical check of LEMMA SPLIT / LEMMA MERGE on the test realizations.
Split one event (twice in the same context, or once in two contexts) and validate the result as a realization;
then merge the twin pair back and validate again."""
from lib import *
import numpy as np


def merge(R, i, j):
    o1, o2 = np.vdot(R.V[:, i], R.psi), np.vdot(R.V[:, j], R.psi)   # <g|psi>, possibly complex
    g = (o1 * R.V[:, i] + o2 * R.V[:, j]) / np.sqrt(abs(o1) ** 2 + abs(o2) ** 2)
    keep = [k for k in range(R.n) if k not in (i, j)]
    V = np.hstack([R.V[:, keep], g[:, None]]); ctx = list(R.ctx[keep]) + [R.ctx[i]]
    # reduce to the span (dimension may drop)
    U, sv, Wh = np.linalg.svd(V, full_matrices=False); k = int((sv > 1e-9 * sv.max()).sum())
    return Real(np.diag(sv[:k]) @ Wh[:k], ctx, R.name + " merged")


for R in all_examples():
    v0 = validate(R)
    # split the first event of the largest context twice, and one event in each of two contexts
    big = max(range(3), key=lambda t: len(R.I[t])); u = R.I[big][0]
    R1 = split(R, u); R2 = split(R1, R1.I[big][1], a=0.8, b=0.6)
    other = [t for t in range(3) if t != big][0]
    R3 = split(R1, R1.I[other][0], a=np.sqrt(0.5), b=np.sqrt(0.5) * 1j)
    M = merge(R1, u, R1.n - 1)
    print("== %s : %s" % (R.name, v0))
    for lab, Q in [("split once", R1), ("split twice same ctx", R2), ("split two ctx", R3), ("split+merge", M)]:
        v = validate(Q)
        print("   %-22s sizes %s dim %d (orig %d) unit %.1e orth %.1e sums %.1e triangles %d lemma1.1 %.1e min c %.4f"
              % (lab, v['sizes'], v['dim'], v0['dim'], v['unit'], v['ctx_orthonormal'], v['ctx_sums'], v['triangles'],
                 v['lemma11'], v['min_c']))
    # E_new = E (+) (-1/2): check spectrum change
    w0 = np.sort(np.linalg.eigvalsh(R.E)); w1 = np.sort(np.linalg.eigvalsh(R1.E))
    print("   spectrum of E after split = old spectrum + {-1/2}: %s"
          % np.allclose(np.sort(np.r_[w0, -0.5]), w1, atol=1e-8))
