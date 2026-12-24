"""Independent referee checks for round5/aligned2 (written from scratch, no code shared with the attack agent).
(1) AL2-DICH subspace identities on synthetic aligned subspace models (complex; sectors overlapping, not orthogonal);
    alpha unitary, beta/gamma Parseval.
(2) Mixed flat models (A-basis = standard basis, s = 1/sqrt10): closed forms, (M-b), (M-d), Y-side, LOWRANK identities.
(3) Exact: P_V for the m = 7 configurations (Fractions), U(m), (11,11) scan, Y-side max, packing lemma (brute force),
    MASS pair inequality (grid), psi-bound tightness 20/81."""
import os
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np, itertools
from fractions import Fraction as F
from math import comb, floor

rng = np.random.default_rng(2026)

def onb_of(S, psi):
    """random ONB of the column space of S (orthonormal columns), rephased so <psi|g> > 0"""
    n = S.shape[1]
    W = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); U, _ = np.linalg.qr(W)
    V = S @ U; ov = V.conj().T @ psi
    return V * (ov / np.abs(ov))[None, :]   # ov = conj(<psi|g>), so <psi|g'> = |ov| > 0

def orth(M):
    U, s, _ = np.linalg.svd(M, full_matrices=False); return U[:, s > 1e-12]

def synth(dY, dZ, extra=1):
    # kappa with sum (k-1/2)^2 = 1/4
    while True:
        e = rng.normal(size=9); e /= np.linalg.norm(e); kap = (1 + e) / 2
        if kap.min() > 1e-2 and kap.max() < 1 - 1e-2: break
    lam = np.sqrt((1 - kap) / 2)
    nR = max(dY + dZ, 1) + extra
    D = 1 + 18 + nR; I = np.eye(D, dtype=complex); psi = I[:, 0]
    u, v, m = [], [], []
    for j in range(9):
        a, b = I[:, 1 + 2 * j], I[:, 2 + 2 * j]
        ph = np.exp(1j * rng.uniform(0, 2 * np.pi))
        uj = a; vj = kap[j] * a + np.sqrt(1 - kap[j] ** 2) * ph * b
        mj = (uj - vj) / np.linalg.norm(uj - vj)
        u.append(uj); v.append(vj); m.append(mj)
    u, v, m = np.array(u).T, np.array(v).T, np.array(m).T
    R = I[:, 19:]
    Ysec = R @ orth(rng.normal(size=(nR, dY)) + 1j * rng.normal(size=(nR, dY))) if dY else np.zeros((D, 0))
    Zsec = R @ orth(rng.normal(size=(nR, dZ)) + 1j * rng.normal(size=(nR, dZ))) if dZ else np.zeros((D, 0))
    GA = onb_of(np.column_stack([psi, u]), psi)
    GY = onb_of(np.column_stack([psi, v, Ysec]), psi)
    GZ = onb_of(np.column_stack([psi, m, Zsec]), psi)
    return kap, lam, psi, u, v, m, Ysec, Zsec, GA, GY, GZ

def proj(B): return B @ B.conj().T

err = 0.0
for trial in range(40):
    dY, dZ = [(0, 0), (0, 2), (2, 0), (1, 1), (2, 1), (1, 2)][trial % 6]
    kap, lam, psi, u, v, m, Ysec, Zsec, GA, GY, GZ = synth(dY, dZ)
    PA, PY, PZ = proj(GA), proj(GY), proj(GZ)
    sA = (psi.conj() @ GA).real; sY = (psi.conj() @ GY).real; sZ = (psi.conj() @ GZ).real
    a = u.conj().T @ GA; b = v.conj().T @ GY; c = m.conj().T @ GZ          # block coords (9 x n)
    rY = GY - np.outer(psi, sY) - v @ b; qZ = GZ - np.outer(psi, sZ) - m @ c  # sector parts
    # sector parts really lie in the sectors
    err = max(err, np.abs(rY - proj(Ysec) @ rY).max() if dY else np.abs(rY).max(),
              np.abs(qZ - proj(Zsec) @ qZ).max() if dZ else np.abs(qZ).max())
    k = kap[:, None]; l = lam[:, None]
    f = [(GA.conj().T @ GY, np.outer(sA, sY) + a.conj().T @ (k * b)),
         (GA.conj().T @ PZ @ GY, np.outer(sA, sY) - a.conj().T @ ((1 - k) / 2 * b)),
         (GA.conj().T @ GZ, np.outer(sA, sZ) + a.conj().T @ (l * c)),
         (GA.conj().T @ PY @ GZ, np.outer(sA, sZ) - a.conj().T @ (k * l * c)),
         (GY.conj().T @ GZ, np.outer(sY, sZ) - b.conj().T @ (l * c) + rY.conj().T @ qZ),
         (GY.conj().T @ PA @ GZ, np.outer(sY, sZ) + b.conj().T @ (k * l * c))]
    for L, Rr in f: err = max(err, np.abs(L - Rr).max())
    # eta forms in A-coordinates (coordinates w.r.t. the ONB g_a)
    C = sum(kap[j] * np.outer(u[:, j], u[:, j].conj()) for j in range(9))
    Cp = sum((1 - kap[j]) / (2 * kap[j]) * np.outer(u[:, j], u[:, j].conj()) for j in range(9))
    P = np.outer(psi, psi.conj()); K = P - C; Kp = P - Cp
    Kinv = P - sum(np.outer(u[:, j], u[:, j].conj()) / kap[j] for j in range(9))
    etaZ = PA @ GZ; etaY = PA @ GY
    err = max(err, np.abs(GA.conj().T @ K @ etaZ - GA.conj().T @ PY @ GZ).max(),
              np.abs(GA.conj().T @ Kp @ etaY - GA.conj().T @ PZ @ GY).max(),
              np.abs(etaY.conj().T @ Kinv @ etaZ + rY.conj().T @ qZ - GY.conj().T @ GZ).max(),
              np.abs(Kinv @ K - PA).max())
    # alpha unitary, beta, gamma Parseval
    al = np.vstack([sA[None, :], a]); be = np.vstack([sY[None, :], b]); ga = np.vstack([sZ[None, :], c])
    err = max(err, np.abs(al @ al.conj().T - np.eye(10)).max(), np.abs(al.conj().T @ al - np.eye(10)).max(),
              np.abs(be @ be.conj().T - np.eye(10)).max(), np.abs(ga @ ga.conj().T - np.eye(10)).max())
    # R_Z maps v_j -> -u_j ; Phi = alpha^* omega
    RZ = 2 * PZ - np.eye(PZ.shape[0])
    err = max(err, np.abs(RZ @ v + u).max())
    om = np.vstack([sY[None, :], -b])
    err = max(err, np.abs(GA.conj().T @ RZ @ GY - al.conj().T @ om).max())
print("(1) AL2-DICH + frames + R_Z on 40 synthetic aligned models: worst error %.2e" % err)

# ---------------- (2) mixed flat models ----------------
s = np.ones(10) / np.sqrt(10); P = np.outer(s, s); I10 = np.eye(10)
def proj_perp_to(vecs, mdim):
    """random rank-mdim projector orthogonal to the given vectors"""
    B = orth(np.column_stack(vecs).astype(float))
    Q = np.eye(10) - B @ B.T
    W = Q @ rng.normal(size=(10, mdim)); Wo = orth(W)
    assert Wo.shape[1] == mdim
    return Wo @ Wo.T
def proj_containing(vecs, perp, mdim):
    """random rank-mdim projector whose range contains vecs and is orthogonal to perp"""
    B = orth(np.column_stack(perp).astype(float)); Q = np.eye(10) - B @ B.T
    V0 = orth(Q @ np.column_stack(vecs))
    W = Q @ rng.normal(size=(10, mdim - V0.shape[1])); W = W - V0 @ (V0.T @ W)
    Wo = orth(np.column_stack([V0, orth(W)]))
    assert Wo.shape[1] == mdim
    return Wo @ Wo.T
def ind(N): x = np.zeros(10); x[list(N)] = 1; return x
def sqrtm_inv(M):
    w, V = np.linalg.eigh(M); return V @ np.diag(w ** -0.5) @ V.T
e2 = 0.0
minphi4, maxphi2, minphi5 = 9, -9, 9
for trial in range(30):
    mm = 1 + trial % 8
    P1 = proj_perp_to([s], mm); P2 = I10 - P - P1
    C = P1 / 3 + 2 * P2 / 3; K = P - C; Cp = P1 + P2 / 4; Kp = P - Cp
    MZ = (I10 + K) / 2; MY = P + C @ C; X = (K + K @ K) / 2
    e2 = max(e2, np.abs(MZ - (5 * P / 6 + I10 / 6 + P1 / 6)).max(), np.abs(MY - (5 * P / 9 + 4 * I10 / 9 - P1 / 3)).max(),
             np.abs(X - (10 * P / 9 - I10 / 9)).max(), np.abs(np.linalg.inv(MZ) - (P + 3 * P1 + 6 * P2)).max(),
             np.abs(np.linalg.inv(K @ K) - (P + 9 * P1 + 9 * P2 / 4)).max(),
             np.abs(I10 + 4 * Kp - (5 * P - 3 * P1)).max(), np.abs(2 * I10 + 3 * K - (5 * P + P1)).max(),
             np.abs((5 * P - 3 * P1) @ K - (5 * P + P1)).max())
    for N in itertools.combinations(range(10), 4):
        N = list(N); sN = s[N]; phi = sN @ np.linalg.solve(C[np.ix_(N, N)], sN); minphi4 = min(minphi4, phi)
    for N in itertools.combinations(range(10), 2):
        N = list(N); sN = s[N]; maxphi2 = max(maxphi2, sN @ np.linalg.solve(Cp[np.ix_(N, N)], sN))
    for N in itertools.combinations(range(10), 5):
        N = list(N); sN = s[N]; minphi5 = min(minphi5, sN @ np.linalg.solve(Cp[np.ix_(N, N)], sN))
print("(2a) closed forms / inverses / LOWRANK operator identities, 30 mixed models: worst %.2e" % e2)
print("     min phi_C over 4-sets - 1 = %.3e (>= 0), max phi_C' over 2-sets - 1 = %.3e (<= 0), min phi_C' over 5-sets - 1 = %.3e (>= 0)"
      % (minphi4 - 1, maxphi2 - 1, minphi5 - 1))
# forced models: two 4-sets N1, N2 with P1 1_N = 0 (m <= 7), check (M-b), (M-d)
e3 = 0.0
for trial in range(40):
    mm = 1 + trial % 7
    N1 = list(rng.choice(10, 4, replace=False))
    kk = trial % 5
    # N2 meeting N1 in kk points
    rest = [x for x in range(10) if x not in N1]
    N2 = list(rng.choice(N1, kk, replace=False)) + list(rng.choice(rest, 4 - kk, replace=False))
    if kk == 4: N2 = list(N1)
    vecs = [s, ind(N1), ind(N2)]
    dimV = np.linalg.matrix_rank(np.column_stack(vecs))
    if 10 - dimV < mm: continue
    P1 = proj_perp_to(vecs, mm); P2 = I10 - P - P1
    C = P1 / 3 + 2 * P2 / 3; K = P - C; MZ = (I10 + K) / 2
    etas = []
    for N in (N1, N2):
        sN = s[N]; CN = C[np.ix_(N, N)]; y = np.linalg.solve(CN, sN)
        e3 = max(e3, abs(sN @ y - 1), np.abs(y - 2.5 * sN).max())
        sz = rng.uniform(0.1, 0.3)
        eta = np.zeros(10); eta[N] = sz * y
        e3 = max(e3, np.abs((K @ eta)[N]).max())           # K eta vanishes on N
        e3 = max(e3, abs(eta @ s - sz))                     # <psi|eta> = s_z
        etas.append((sz, eta))
    (s1, x1), (s2, x2) = etas
    z1 = sqrtm_inv(MZ) @ x1; z2 = sqrtm_inv(MZ) @ x2
    k = len(set(N1) & set(N2))
    e3 = max(e3, abs(z1 @ z2 - (5 / 8) * s1 * s2 * (6 * k - 8)))
    # main part coordinates: zeta has coordinate c_j = (lambda_j)^-1 * (eta on u_j): check c^1 = 0 <=> P1 eta = 0
    e3 = max(e3, np.abs(P1 @ x1).max())
print("(2b) forced 4-set models: phi=1, C_N^-1 s_N = 5/2 s_N, K eta = 0 on N, zeta-Gram (5/8)ss'(6k-8), P1 eta = 0: worst %.2e" % e3)
# Y side: size-2 (P1 1_N = 0) and size-5 (P2 1_N = 0) Gram formulas
e4 = 0.0
for trial in range(40):
    typ = trial % 3
    if typ == 0:   # two 2-sets
        N1 = list(rng.choice(10, 2, replace=False)); kk = trial % 3
        N2 = list(N1) if kk == 2 else (list(rng.choice(N1, kk, replace=False)) +
              list(rng.choice([x for x in range(10) if x not in N1], 2 - kk, replace=False)))
        mm = 1 + trial % 7
        vecs = [s, ind(N1), ind(N2)]
        if 10 - np.linalg.matrix_rank(np.column_stack(vecs)) < mm: continue
        P1 = proj_perp_to(vecs, mm)
    elif typ == 1:  # two 5-sets: P2 1_N = 0  <=>  (I-P)1_N in range P1
        N1 = list(rng.choice(10, 5, replace=False)); kk = 1 + trial % 5
        N2 = list(rng.choice(N1, kk, replace=False)) + list(rng.choice([x for x in range(10) if x not in N1], 5 - kk, replace=False))
        w1 = (I10 - P) @ ind(N1); w2 = (I10 - P) @ ind(N2)
        r = np.linalg.matrix_rank(np.column_stack([w1, w2]))
        mm = r + trial % (9 - r)
        P1 = proj_containing([w1, w2], [s], mm)
    else:            # a 2-set N1 (P1 1_N1 = 0) and a 5-set N2 (P2 1_N2 = 0): needs <(I-P)1_N2, 1_N1> = 0
        N1 = list(rng.choice(10, 2, replace=False)); N2 = [x for x in range(10) if x not in N1][:5]
        w2 = (I10 - P) @ ind(N2)
        if trial == 2: print("     size2+size5 compatibility <(I-P)1_N5|1_N2> =", round(w2 @ ind(N1), 12), "(the two cannot coexist)")
        continue
    P2 = I10 - P - P1; C = P1 / 3 + 2 * P2 / 3; K = P - C; Cp = P1 + P2 / 4
    Kinv = np.linalg.inv(K)
    out = []
    for N in (N1, N2):
        sN = s[N]; y = np.linalg.solve(Cp[np.ix_(N, N)], sN)
        target = 5 if len(N) == 2 else 2
        e4 = max(e4, abs(sN @ y - 1), np.abs(y - target * sN).max())
        sy = rng.uniform(0.1, 0.3); eta = np.zeros(10); eta[N] = sy * y
        e4 = max(e4, np.abs(((P - Cp) @ eta)[N]).max())
        out.append((sy, Kinv @ eta))
    (s1, o1), (s2, o2) = out; k = len(set(N1) & set(N2))
    pred = (5 / 2) * s1 * s2 * (9 * k / 4 - 1 / 2) if len(N1) == 2 else (2 / 5) * s1 * s2 * (9 * k - 20)
    e4 = max(e4, abs(o1 @ o2 - pred))
print("(2c) Y-side forced models (size 2 and 5): phi'=1, C'_N^-1 s_N = 5 s_N / 2 s_N, omega-Gram formulas: worst %.2e" % e4)

# ---------------- (3) exact ----------------
def Um(m):
    a = F(2 * m) - F(m * m, 5); b = F(25, 8) * ((9 - m) - F((9 - m) ** 2, 10))
    return min(floor(a), floor(b))
print("(3a) U(m) =", [Um(m) for m in range(1, 9)])
# exact projector onto V = span(1, 1_N1, 1_N2) with Fractions (Gram-Schmidt)
def exact_PV(vecs):
    basis = []
    for v in vecs:
        w = [F(x) for x in v]
        for bvec in basis:
            c = sum(x * y for x, y in zip(w, bvec)) / sum(y * y for y in bvec)
            w = [x - c * y for x, y in zip(w, bvec)]
        if any(x != 0 for x in w): basis.append(w)
    n = len(vecs[0])
    PV = [[sum(bv[i] * bv[j] / sum(y * y for y in bv) for bv in basis) for j in range(n)] for i in range(n)]
    return PV, len(basis)
for k in range(3):
    N1 = [0, 1, 2, 3]; N2 = list(range(4 - k, 8 - k))
    PV, r = exact_PV([[1] * 10, [1 if i in N1 else 0 for i in range(10)], [1 if i in N2 else 0 for i in range(10)]])
    P1 = [[(1 if i == j else 0) - PV[i][j] for j in range(10)] for i in range(10)]
    vals = sorted(set(P1[i][j] for i in range(10) for j in range(10) if i != j))
    half = [(i, j) for i in range(10) for j in range(i + 1, 10) if P1[i][j] == F(-1, 2)]
    # number of pairs that F4 (N1, N2) does not cover and that are not (P1)=-1/2
    cov = set(itertools.combinations(N1, 2)) | set(itertools.combinations(sorted(N2), 2))
    need = [(i, j) for i in range(10) for j in range(i + 1, 10) if (i, j) not in cov and (i, j) not in half]
    print("(3b) m=7, k=%d: rank V=%d, offdiag P1 values %s, (P1)=-1/2 pairs %s, pairs needing size-3 cover %d (> 30?)"
          % (k, r, [str(x) for x in vals], half, len(need)))
# (11,11) scan, independent
for m in range(1, 9):
    U = Um(m); surv = []
    for a in range(6):
        for b in range(a + 1):
            n4 = a + b
            if n4 > 11 or n4 < max(3, 10 - 2 * m): continue
            if (3 - a) * (3 - b) > U - 3: continue
            if a == 5 and b > 0: continue
            if n4 >= 2:
                S = (F(comb(a, 2) + comb(b, 2)) * F(16, 9) + F(a * b) * F(16, 10)) / (n4 - 1)
                if S < 10 - 2 * m: continue
            surv.append((a, b))
    print("(3c) (11,11) m=%d survivors (n+>=n-): %s" % (m, surv if surv else "NONE"))
best = max((F(n3, 2) + F(3 * n4, 4) + F(9 * n5, 10), (n2, n3, n4, n5)) for n2 in range(11) for n3 in range(11)
           for n4 in range(11) for n5 in range(11) if n2 + n3 + n4 + n5 == 10 and n2 + n5 <= 1)
print("(3d) (10,12) Y-side max =", best)
# packing lemma brute force: 4-subsets of [10] pairwise meeting in <= 1 point
subs = [frozenset(c) for c in itertools.combinations(range(10), 4)]
adj = {S: [T for T in subs if T != S and len(S & T) <= 1] for S in subs}
first = frozenset(range(4)); maxsize = 0; fives = []
def ext(clique, cand):
    global maxsize
    maxsize = max(maxsize, len(clique))
    if len(clique) == 5: fives.append(list(clique)); return
    for i, T in enumerate(cand):
        ext(clique + [T], [U for U in cand[i + 1:] if len(U & T) <= 1])
ext([first], sorted(adj[first], key=sorted))
allr2 = all(all(sum(1 for S in f if p in S) == 2 for p in range(10)) for f in fives)
cross = any(all(len(T & S) >= 2 for S in f) for f in fives for T in subs)
print("(3e) packing: max family containing {0,1,2,3} = %d; #5-families = %d; all r_p = 2: %s; some 4-set meets all five in >=2: %s"
      % (maxsize, len(fives), allr2, cross))
# MASS pair inequality: sup_t 1/(1+t) + 1/(1+p/t) vs 16/(8+|W|) for p >= W^2/64
worst = -9
for W in [1, 2, 4, 5, 8]:
    for p in np.concatenate([np.linspace(W * W / 64, 1.5, 400), [W * W / 64]]):
        t = np.exp(np.linspace(-12, 12, 20001)); g = 1 / (1 + t) + 1 / (1 + p / t)
        worst = max(worst, g.max() - 16 / (8 + W))
print("(3f) MASS pair inequality: max over grid of sup_t g - 16/(8+|W|) = %.3e (<= 0)" % worst)
# psi-bound tightness for (5,0), m = 3
T = F(1, 8); cz = 1 / (10 * (1 + T)); X3 = 1 - 5 * cz; n3 = 6
lhs_sq = F(1, 10) * (5 * 5 * T / (1 + T) ** 2)
print("(3g) (5,0), m=3: c_z(F4) = %s, X3 = %s (<= m/5 = 3/5), LHS = %s, RHS = X3(n3-10X3) = %s" % (cz, X3, lhs_sq, X3 * (n3 - 10 * X3)))
