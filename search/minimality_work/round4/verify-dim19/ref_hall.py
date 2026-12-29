# Referee check for HALL-H and D19-DEG1.
# Part 1 (all 21 realizations, all ordered pairs (X,Y), all R subset X with |R| <= 3):
#   m(R) <= m(N_Y(R)); report the minimum gap for pairs with dim(S_X cap S_Y) = 1 and N_Y(R) != Y, positive events.
# Part 2 (synthetic d = 19 two-context configurations, no GHZ conditions): planted Hall-tight sets R, S = N_Y(R),
#   |R| = |S| = r = 1..5: check X[R, Y\S] = 0, X_RS and X' invertible, m(R) < m(S), singular values {1, k_j};
#   for r = 1 also the D19-DEG1 facts: row a = (s_a/s_b) e_b, U_A cap U_B = 0, g_a perp U_A + U_B, rank 18, c_a < c_b.
# Part 3: zero-block lemma: random n x n matrices with a p x q zero block are singular iff p + q > n (generic test).
import os, sys, itertools
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import warnings; warnings.filterwarnings("ignore")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases

print("Part 1")
for R in base_realizations() + extra_realizations() + split_realizations():
    R = fix_phases(R)
    G = R.V.conj().T @ R.V; s = (R.V.conj().T @ R.psi).real; c = s ** 2
    adj = np.abs(G) > 1e-9; np.fill_diagonal(adj, False)
    worst_all, worst_k1 = -9, -9
    for k in range(3):
        for l in range(3):
            if k == l: continue
            kdim = len(R.I[k]) + len(R.I[l]) - np.linalg.matrix_rank(R.V[:, list(R.I[k]) + list(R.I[l])], tol=1e-9)
            for r in (1, 2, 3):
                for Rs in itertools.combinations(R.I[k], r):
                    N = [y for y in R.I[l] if adj[list(Rs), y].any()]
                    gap = c[list(Rs)].sum() - c[N].sum()
                    worst_all = max(worst_all, gap)
                    if kdim == 1 and len(N) < len(R.I[l]) and c.min() > 1e-12:
                        worst_k1 = max(worst_k1, gap)
    print("  %-42s max m(R)-m(N(R)) %+.3e   [pairs with k=1, positive, N!=Y: %+.3e]" % (R.name[:42], worst_all, worst_k1))

print("Part 2")
rng = np.random.default_rng(2026)
d = 19
def rand_unitary(n):
    Q, Rr = np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))); return Q * (np.diag(Rr) / np.abs(np.diag(Rr)))
def rephase(Vm, psi):
    ov = Vm.conj().T @ psi; return Vm * (ov / np.abs(ov))[None, :]
worst = dict(row=0, blk0=0, sv=0)
for trial in range(40):
    kj = rng.uniform(0.05, 0.95, 9)
    Q = rand_unitary(d); psi = Q[:, 0]; U = Q[:, 1:10]; Nn = Q[:, 10:19]
    Vv = U * kj + Nn * np.sqrt(1 - kj ** 2)
    SB = np.column_stack([psi, Vv]); SA = np.column_stack([psi, U])
    gB = rephase(SB @ rand_unitary(10), psi)
    r = 1 + trial % 5
    S = list(range(r))
    # R-vectors: (Pi_B|S_A)^{-1} span(g_S); Pi_B|S_A in coordinates (psi,u_j) -> (psi,v_j) is diag(1,k)
    coordsB = SB.conj().T @ gB[:, S]                       # coordinates of g_S in (psi, v_j)
    coordsA = coordsB / np.concatenate([[1.0], kj])[:, None]
    Wr = SA @ coordsA
    Qr, _ = np.linalg.qr(Wr); Qr = Qr @ rand_unitary(r)       # orthonormal basis of the planted r-dim subspace
    comp = SA - Qr @ (Qr.conj().T @ SA); Qc, sv, _ = np.linalg.svd(comp, full_matrices=False); Qc = Qc[:, :10 - r] @ rand_unitary(10 - r)
    gA = rephase(np.column_stack([Qr, Qc]), psi)
    X = gA.conj().T @ gB; sA = (gA.conj().T @ psi).real; sBv = (gB.conj().T @ psi).real
    Rset = list(range(r)); Sc = [y for y in range(10) if y not in S]; Rc = [x for x in range(10) if x not in Rset]
    blk0 = np.abs(X[np.ix_(Rset, Sc)]).max(); worst['blk0'] = max(worst['blk0'], blk0)
    NY = [y for y in range(10) if np.abs(X[Rset, y]).max() > 1e-9]
    smin_RS = np.linalg.svd(X[np.ix_(Rset, S)], compute_uv=False).min(); smin_p = np.linalg.svd(X[np.ix_(Rc, Sc)], compute_uv=False).min()
    mR, mS = (sA[Rset] ** 2).sum(), (sBv[S] ** 2).sum()
    svs = np.sort(np.linalg.svd(X, compute_uv=False)); worst['sv'] = max(worst['sv'], np.abs(svs - np.sort(np.concatenate([[1.0], kj]))).max())
    extra = ""
    if r == 1:
        a, b = 0, 0
        worst['row'] = max(worst['row'], np.abs(X[a] - (sA[a] / sBv[b]) * np.eye(10)[b]).max())
        UA, UB = gA[:, 1:], gB[:, 1:]
        rk = np.linalg.matrix_rank(np.column_stack([UA, UB]), tol=1e-9)
        orth = np.abs(gA[:, a].conj() @ np.column_stack([UA, UB])).max()
        nAb = int((np.abs(X[:, b]) > 1e-9).sum())
        extra = " | r=1: rank(U_A+U_B)=%d max|<g_a|U>|=%.0e c_a=%.4f<c_b=%.4f |N_A(b)|=%d" % (rk, orth, sA[a] ** 2, sBv[b] ** 2, nAb)
    if trial < 10 or (r == 1 and trial < 25):
        print("  trial %2d r=%d: N_Y(R)==S %s, max|X[R,Y\\S]| %.0e, smin X_RS %.3f, smin X' %.3f, m(R)=%.4f < m(S)=%.4f %s%s"
              % (trial, r, NY == S, blk0, smin_RS, smin_p, mR, mS, mR < mS, extra))
    assert NY == S and smin_RS > 1e-6 and smin_p > 1e-6 and mR < mS
print("  all 40 trials: N_Y(R) = S, both blocks invertible, m(R) < m(S); max sv error %.1e; max row-a error (r=1) %.1e" % (worst['sv'], worst['row']))

print("Part 3")
bad = 0
for n in range(2, 9):
    for p in range(0, n + 1):
        for q in range(0, n + 1):
            M = rng.normal(size=(n, n)); M[:p, :q] = 0
            sing = np.linalg.svd(M, compute_uv=False).min() < 1e-9
            if sing != (p + q > n): bad += 1
print("  generic n x n with p x q zero block: singular iff p+q > n; mismatches:", bad)
