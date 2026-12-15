"""Extremal realizations (n = 2d - 7) whose trine components are rays of C^3 (RESULTS.md 4.8, 1.3).

Normal form of Proposition 1.7: g_v = sqrt(c_v) psi + u_v (x) e_k + (sector part), |u_v|^2 = 8 c_v.  Ray hypothesis:
u_v = sqrt(8 c_v) sqrt(3/2) (P_v - 1/3) for a rank-one projector P_v on C^3 (true for H33, with the Hesse rays).
With x_vw = |<r_v|r_w>|^2 everything is a function of the rays, the probabilities and the sector coordinates s_v:
  same context:      <g_v|g_w> = sqrt(c_v c_w) (12 x_vw - 3) + s_v . s_w          (must be the identity matrix)
  different contexts: G_vw = sqrt(c_v c_w) (3 - 6 x_vw) + s_v^(kl) . s_w^(kl)      (0, or else x_vw = 0: an edge)
So each context is a weighted projective 2-design of C^3 extended by its sector columns, and two events of different
contexts are adjacent only if their rays are orthogonal.  The search minimises
  sum_cross G^2 (6 sqrt(c c') x)^2 + lam * sum_contexts |Gram - 1|^2,   lam = 1, 10, 100,
by L-BFGS from random starts and reports the support of G, its triangles, the probabilities and the distinct rays.

usage: python3 search/extremal_rays.py x y z starts seed      (sector dimensions of Q_12, Q_13, Q_23)
       (0,0,3): contexts (9,12,12), H33.   (1,1,1): contexts (11,11,11).   (0,1,3): (10,12,13), blow-ups of H33.
"""
import sys
import autograd.numpy as np
from autograd import value_and_grad
from scipy.optimize import minimize
import numpy as onp
PAIRS = ((0, 1), (0, 2), (1, 2))

def layout(x, y, z):
    sec = {(0, 1): x, (0, 2): y, (1, 2): z}
    sizes = [9 + sum(m for kl, m in sec.items() if k in kl) for k in range(3)]
    cols = {}                                         # columns of the sector block of context k that belong to Q_kl
    for k in range(3):
        p = 0
        for kl in PAIRS:
            if k in kl: cols[k, kl] = (p, p + sec[kl]); p += sec[kl]
    return sizes, sec, cols

def unpack(v, sizes):
    out, p = [], 0
    for n in sizes:
        q = n - 9
        a = v[p:p + 3 * n].reshape(n, 3); p += 3 * n
        b = v[p:p + 3 * n].reshape(n, 3); p += 3 * n
        w = v[p:p + n]; p += n
        s = v[p:p + n * q].reshape(n, q); p += n * q
        nrm = np.sqrt(np.sum(a * a + b * b, axis=1))[:, None]
        out.append((a / nrm, b / nrm, w * w, s))
    return out

def overlap(A, B):                                    # |<r|r'>|^2 for rays r = a + i b
    re = A[0] @ B[0].T + A[1] @ B[1].T; im = A[0] @ B[1].T - A[1] @ B[0].T
    return re * re + im * im

def parts(v, sizes, cols):
    C = unpack(v, sizes); within, cross = [], {}
    for k, (a, b, c, s) in enumerate(C):
        rc = np.sqrt(c)[:, None]
        within.append(rc * rc.T * (12 * overlap(C[k], C[k]) - 3) + s @ s.T)
    for (k, l) in PAIRS:
        x = overlap(C[k], C[l]); rr = np.sqrt(C[k][2])[:, None] * np.sqrt(C[l][2])[None, :]
        i0, i1 = cols[k, (k, l)]; j0, j1 = cols[l, (k, l)]
        sect = C[k][3][:, i0:i1] @ C[l][3][:, j0:j1].T
        cross[k, l] = (rr * (3 - 6 * x) + sect, 6 * rr * x, x)
    return C, within, cross

def objective(v, sizes, cols, lam):
    C, within, cross = parts(v, sizes, cols); f = 0.0
    for W in within: f = f + lam * np.sum((W - np.eye(W.shape[0])) ** 2)
    for G, D, x in cross.values(): f = f + np.sum(G * G * D * D)
    return f
vg = value_and_grad(objective)

def start(rng, sizes):
    v = []
    for n in sizes:
        q = n - 9
        v += [rng.normal(size=3 * n), rng.normal(size=3 * n), onp.sqrt(1 / n) * (1 + 0.2 * rng.normal(size=n)),
              onp.sqrt(max(1 - 9 / n, 0) / max(q, 1)) * rng.normal(size=n * q)]
    return onp.concatenate(v)

def report(v, sizes, cols):
    C, within, cross = parts(v, sizes, cols)
    orth = max(onp.abs(W - onp.eye(len(W))).max() for W in within)
    S = {kl: onp.abs(G) > 1e-4 for kl, (G, D, x) in cross.items()}
    tri = int(onp.sum((S[0, 1].astype(int) @ S[1, 2].astype(int)) * S[0, 2]))
    edges = sum(int(m.sum()) for m in S.values())
    c = onp.concatenate([onp.array(t[2]) for t in C])
    rays = onp.concatenate([onp.array(t[0]) + 1j * onp.array(t[1]) for t in C]); reps = []
    for r in rays:
        if not any(abs(abs(onp.vdot(r, s)) - 1) < 1e-6 for s in reps): reps.append(r)
    badedge = max(float(onp.abs(x[S[kl]]).max()) if S[kl].any() else 0.0 for kl, (G, D, x) in cross.items())
    return orth, edges, tri, c, len(reps), badedge

def run(xyz, starts, seed):
    sizes, sec, cols = layout(*xyz); rng = onp.random.default_rng(seed); hits = 0
    print(f"sector dimensions {xyz}: contexts {tuple(sizes)}, {sum(sizes)} events, d = {17 + sum(xyz)}", flush=True)
    for s in range(starts):
        v = start(rng, sizes)
        for lam, its in ((1.0, 6000), (10.0, 6000), (100.0, 30000)):
            if lam == 100.0 and r.fun > 1e-4: break   # stuck at a positive local minimum: skip the long last stage
            r = minimize(vg, v, args=(sizes, cols, lam), jac=True, method="L-BFGS-B",
                         options=dict(maxiter=its, maxfun=2 * its, ftol=1e-24, gtol=1e-13)); v = r.x
        orth, edges, tri, c, nrays, badedge = report(v, sizes, cols)
        ok = r.fun < 1e-14 and orth < 1e-6 and tri == 0 and c.min() > 1e-6; hits += ok
        print(f"  start {s}: f = {r.fun:.1e}, orth {orth:.0e}, edges {edges}, triangles {tri}, "
              f"c in [{c.min():.4f}, {c.max():.4f}], distinct rays {nrays}, max overlap on an edge {badedge:.0e}"
              + ("   <== realization" if ok else ""), flush=True)
    print(f"sector dimensions {xyz}: {hits} realizations with all probabilities positive in {starts} starts", flush=True)

if __name__ == "__main__":
    run(tuple(int(t) for t in sys.argv[1:4]), int(sys.argv[4]), int(sys.argv[5]))
