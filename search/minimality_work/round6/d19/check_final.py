"""(1) Z9(a) on test realizations: rank Z^W_XY = d - |W| whenever S_X + S_W = S_Y + S_W = C^d; Z vanishes exactly on uncovered non-edges.
(2) multi-event certificates: <S,G> = mu - sum c for actual Gram matrices plus the arc terms (identity), all 2- and 3-subsets sampled.
(3) bad graph of every 9/10/11-event context: pairs, u-sums, vertex cover number.
(4) sigma identity: for generic rank-9 projector triples in C^18: sigma_BC = tr|S|/2 - 17/4 - tr E^2/2 + tr(A'E) >= 1/4 - tr E^2/2."""
import os, sys, json, itertools
os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20'); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np; from fractions import Fraction as Fr
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
from cert_multi import CASES, build, constraints
rng = np.random.default_rng(3)
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "cert_multi.json")))
SM = {k: (m, arcs, mu, np.array([[float(v) for v in r] for r in build(m, arcs, mu, [Fr(s) for s in D[k]])]), [float(Fr(s)) for s in D[k]]) for k, (m, arcs, mu) in CASES.items()}
nZ = 0; badrank = 0; errz = 0; errS = 0; nS = 0
for R in base_realizations() + extra_realizations() + split_realizations():
    fix_phases(R); V = R.V; d = R.D; G = V.conj().T @ V; adj = np.abs(G) > 1e-9; s = (V.conj().T @ R.psi).real; c = s**2
    for X, Y, W in itertools.permutations(range(3)):
        IX, IY, IW = R.I[X], R.I[Y], R.I[W]
        Z = V[:, IX].conj().T @ (np.eye(d) - R.Pi[W]) @ V[:, IY]
        cov = adj[np.ix_(IX, IY)] | ((adj[np.ix_(IX, IW)].astype(int) @ adj[np.ix_(IW, IY)].astype(int)) > 0)
        errz = max(errz, np.abs(Z[~cov]).max() if (~cov).any() else 0)
        errz = max(errz, np.abs((Z - G[np.ix_(IX, IY)])[adj[np.ix_(IX, IY)]]).max())
        r1 = np.linalg.matrix_rank(np.hstack([V[:, IX], V[:, IW]]), tol=1e-8); r2 = np.linalg.matrix_rank(np.hstack([V[:, IY], V[:, IW]]), tol=1e-8)
        if r1 == d and r2 == d:
            nZ += 1; rz = np.linalg.matrix_rank(Z, tol=1e-8); badrank += (rz != d - len(IW))
    # certificates on random triples
    for X in range(3):
        for (Y, Zc) in (((X+1) % 3, (X+2) % 3), ((X+2) % 3, (X+1) % 3)):
            for name, (m, arcs, mu, S, lam) in SM.items():
                for _ in range(20):
                    idx = rng.choice(R.I[X], m, replace=False)
                    vec = np.column_stack([R.psi] + [s[i]*V[:, i] for i in idx] + [R.Pi[Y] @ (s[i]*V[:, i]) for i in idx] + [R.Pi[Zc] @ (s[i]*V[:, i]) for i in idx])
                    Gm = (vec.conj().T @ vec).real; lhs = np.sum(S*Gm)
                    arcterm = sum(l * Gm[1+m+i, 1+2*m+j] for l, (i, j) in zip(lam[-len(arcs):], arcs))
                    errS = max(errS, abs(lhs - (float(mu) - c[idx].sum() - arcterm))); nS += 1
                    assert lhs > 0
    out = []
    for X in range(3):
        if len(R.I[X]) > 11: continue
        Y, Zc = (X+1) % 3, (X+2) % 3; I = R.I[X]
        P = adj[np.ix_(I, R.I[Y])].astype(int) @ adj[np.ix_(R.I[Y], R.I[Zc])].astype(int) @ adj[np.ix_(R.I[Zc], I)].astype(int)
        bad = [(i, j) for i in range(len(I)) for j in range(i+1, len(I)) if (P[i, j] == 0 or P[j, i] == 0) and c[I[i]] > 1e-12 and c[I[j]] > 1e-12]
        uu = [2 - 9*(c[I[i]] + c[I[j]]) for i, j in bad]
        tau = next(k for k in range(len(I)) if any(all(set(e) & set(T) for e in bad) for T in itertools.combinations(range(len(I)), k)))
        out.append("|X|=%d bad %d min u-sum %s cover %d" % (len(I), len(bad), "%.3f" % min(uu) if uu else "-", tau))
    print("%-48s %s" % (R.name[:48], "; ".join(out)))
print("(1) orientations with S_X+S_W=S_Y+S_W=C^d: %d, rank failures %d, zero/edge pattern err %.1e" % (nZ, badrank, errz))
print("(2) certificate identity on %d samples: err %.1e, <S,G> > 0 always" % (nS, errS))
worst = 0; mn = 9
for t in range(200):
    Q = []
    for k in range(3):
        A = rng.normal(size=(18, 9)) + 1j*rng.normal(size=(18, 9)); q, _ = np.linalg.qr(A); Q.append(q @ q.conj().T)
    A, B, C = Q; E = A + B + C - 1.5*np.eye(18); S = B + C - np.eye(18)
    k = np.linalg.eigvalsh(S); kap = k[9:]; sig = np.sum(kap*(1-kap)) - 2
    tE2 = np.trace(E@E).real; tA = np.trace(A@E).real
    worst = max(worst, abs(sig - (np.abs(k).sum()/2 - 17/4 - tE2/2 + tA)), abs(np.trace(E))); mn = min(mn, sig - (0.25 - tE2/2))
print("(4) sigma identity err %.1e, min(sigma - 1/4 + trE^2/2) = %.4f >= 0" % (worst, mn))
