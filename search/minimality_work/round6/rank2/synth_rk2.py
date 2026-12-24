"""Synthetic subspace models for a 10-event context with rank-two E and seven common trine planes (round 6, rank2).
NOT GHZ realizations (no events).  Only subspace-level identities are checked; per-vector identities are tested on
random vectors of the relevant subspaces (they hold for every vector, hence for events).

Model (10,10,x):  C^d = C psi (+) T_1 (+) ... (+) T_7 (+) R,  d = 15 + n.
  On T_k the three contexts are the real lines at 0, 120, 240 degrees.  In R: A_R, B_R (dim 2), C_R (dim k = x - 8),
  constrained by tr(P_{A_R} P_{B_R} P_{C_R}) = -1/8 (the triple constraint; complex equation), solved by Newton
  (minimum-norm steps) on the real parameters of a basis of C_R.
Family 'bc': the pair (B, C) of the rank-one seven-plane model of round5/seven/synth_bc.py, with B renamed A here
(B has rank two and seven planes there, Prop 3.78(f)), the rank-one context renamed Y, C renamed Z.
"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

def unit(v): return v / np.linalg.norm(v)
def orth(M, tol=1e-9):
    if M.shape[1] == 0: return M
    u, s, vh = np.linalg.svd(M, full_matrices=False); return u[:, s > tol]
def projm(Q): return Q @ Q.conj().T
def cr(rng, *shape): return rng.normal(size=shape) + 1j * rng.normal(size=shape)

def build_general(n, k, rng, real=False, max_tries=200):
    d = 15 + n
    for _ in range(max_tries):
        Qd, _ = np.linalg.qr(rng.normal(size=(d, d)) + (0 if real else 1j) * rng.normal(size=(d, d)))
        e = [Qd[:, i] for i in range(d)]
        psi = e[0]
        tri = lambda j, ang: np.cos(ang) * e[1 + 2 * j] + np.sin(ang) * e[2 + 2 * j]
        Rb = np.column_stack(e[15:])                       # d x n ONB of R
        rnd = (lambda *s: rng.normal(size=s)) if real else (lambda *s: cr(rng, *s))
        a = orth(Rb @ rnd(n, 2)); b = orth(Rb @ rnd(n, 2))
        PA, PB = projm(a), projm(b)
        X = rnd(n, k)
        def f(Xv):
            C = orth(Rb @ Xv); return np.trace(PA @ PB @ projm(C)) + 1 / 8
        ok = False
        for it in range(60):
            val = f(X)
            if abs(val) < 1e-14: ok = True; break
            # numerical Jacobian w.r.t. real (and imaginary) parts
            cols = []; h = 1e-7
            for idx in np.ndindex(X.shape):
                for ph in ([1.0] if real else [1.0, 1j]):
                    dX = np.zeros_like(X, dtype=complex); dX[idx] = h * ph
                    dv = (f(X + dX) - val) / h
                    cols.append([dv.real, dv.imag] if not real else [dv.real])
            J = np.array(cols).T                       # (2 or 1) x p
            rhs = -np.array([val.real, val.imag]) if not real else -np.array([val.real])
            step = np.linalg.lstsq(J, rhs, rcond=None)[0]
            t = 1.0
            # backtracking
            for _bt in range(20):
                dX = np.zeros_like(X, dtype=complex); i = 0
                for idx in np.ndindex(X.shape):
                    for ph in ([1.0] if real else [1.0, 1j]):
                        dX[idx] += t * step[i] * ph; i += 1
                if abs(f(X + dX)) < abs(val): X = X + dX; break
                t /= 2
            else:
                break
        if not ok: continue
        c = orth(Rb @ X)
        SA = np.column_stack([psi] + [tri(j, 0) for j in range(7)] + [a[:, 0], a[:, 1]])
        SB = np.column_stack([psi] + [tri(j, 2 * np.pi / 3) for j in range(7)] + [b[:, 0], b[:, 1]])
        SC = np.column_stack([psi] + [tri(j, 4 * np.pi / 3) for j in range(7)] + [c[:, i] for i in range(k)])
        return model(d, psi, SA, SB, SC, Rb, tag="general n=%d k=%d %s" % (n, k, "real" if real else "complex"))
    raise RuntimeError("no configuration")

def model(d, psi, SA, SB, SC, Rb, tag=""):
    P = np.outer(psi, psi.conj())
    PA, PB, PC = projm(SA), projm(SB), projm(SC)
    E = PA + PB + PC - 1.5 * np.eye(d) - 1.5 * P
    return dict(d=d, psi=psi, SA=SA, SB=SB, SC=SC, PA=PA, PB=PB, PC=PC, P=P, E=E, Rb=Rb, tag=tag)

def build_bc(x, rng, real=False, wide=False):
    sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round5/seven')
    from synth_bc import build
    M = build(x, rng, real=real, wide=wide)
    # rename: rank-two context B -> 'A', rank-one context A -> 'Y', C -> 'Z'
    SA = np.column_stack(M['SB']); SB = np.column_stack(M['SA']); SC = np.column_stack(M['SC'])
    d = M['d']
    return model(d, M['psi'], SA, SB, SC, None, tag="bc x=%d %s%s" % (x, "real" if real else "complex", " wide" if wide else ""))
