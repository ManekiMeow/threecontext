# Referee check for BLOCK-L1 and DEG1-E (independent implementation of the two-subspace decomposition).
# For every realization, every pair (Y,Z) and every event x of the third context X:
#   4||E g_x||^2 = sum_j (2k+1)^2|<p_j|g_x>|^2 + (2k-1)^2|<m_j|g_x>|^2 + ||P_secY w||^2 + ||P_secZ w||^2
#                  + 9||P_cap w||^2 + ||P_rest w||^2     (exact, any d)        -- BLOCK-L1 with all remainders
#   and the decomposition W = blocks (+) secY (+) secZ (+) cap (+) rest is complete and orthogonal.
# For every 10-event context A and every a in A (DEG1-E ingredients, any d):
#   U'_a = A' cap w_a^perp has dim 8 and lies in span(A\a); tr(P_span(A\a) E^2) = 9c_a/4; tr(P_U' E^2) <= 9c_a/4;
#   sum_j (2k_j+1)^2 <p_j|P_U'|p_j> + (2k_j-1)^2 <m_j|P_U'|m_j> <= 4 tr(P_U' E^2)   ((k,p,m) = blocks of the other pair).
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import warnings; warnings.filterwarnings("ignore")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases

def onb(M, tol=1e-9):
    if M.shape[1] == 0: return M
    U, s, _ = np.linalg.svd(M, full_matrices=False); return U[:, s > tol]

def null_cols(M, tol=1e-9):
    # orthonormal basis of the kernel of M (columns in the domain)
    if M.shape[1] == 0: return np.zeros((0, 0))
    U, s, Vh = np.linalg.svd(M); r = int((s > tol).sum()); return Vh[r:].conj().T

def decomp(R, k, l, tol=1e-7):
    D = R.D
    Wb = onb(np.eye(D) - R.P)                         # W = psi^perp
    Uk = onb(R.Pi[k] - R.P); Ul = onb(R.Pi[l] - R.P)
    X, kap, Yh = np.linalg.svd(Uk.conj().T @ Ul)       # full_matrices: X (dk x dk), Yh (dl x dl)
    u = Uk @ X; v = Ul @ Yh.conj().T
    nb = len(kap)
    J = [j for j in range(nb) if tol < kap[j] < 1 - tol]
    capj = [j for j in range(nb) if kap[j] >= 1 - tol]
    p = np.column_stack([(u[:, j] + v[:, j]) / np.sqrt(2 * (1 + kap[j])) for j in J]) if J else np.zeros((D, 0))
    m = np.column_stack([(u[:, j] - v[:, j]) / np.sqrt(2 * (1 - kap[j])) for j in J]) if J else np.zeros((D, 0))
    cap = u[:, capj] if capj else np.zeros((D, 0))
    # sectors: u_j with kap_j = 0 or beyond the length of kap (kernel of Ul^* Uk), likewise for v
    secY = Uk @ null_cols(Ul.conj().T @ Uk) if Uk.shape[1] else np.zeros((D, 0))
    secZ = Ul @ null_cols(Uk.conj().T @ Ul) if Ul.shape[1] else np.zeros((D, 0))
    S = onb(np.column_stack([Uk, Ul]))
    rest = onb(Wb - S @ (S.conj().T @ Wb))
    return np.asarray(kap[J]), p, m, cap, secY, secZ, rest

worst = dict(blk=0, comp=0, ineq=-9, deg1E=-9, idA=0, dimU=0, inU=0, blkE=-9)
for R in base_realizations() + extra_realizations() + split_realizations():
    R = fix_phases(R)
    s = (R.V.conj().T @ R.psi).real; c = s ** 2
    line = []
    for (k, l) in [(0, 1), (0, 2), (1, 2)]:
        mctx = 3 - k - l
        kap, p, m, cap, sY, sZ, rest = decomp(R, k, l)
        pieces = np.column_stack([R.psi[:, None], p, m, cap, sY, sZ, rest])
        comp = np.abs(pieces.conj().T @ pieces - np.eye(pieces.shape[1])).max() + abs(pieces.shape[1] - R.D)
        worst['comp'] = max(worst['comp'], comp)
        for x in R.I[mctx]:
            g = R.V[:, x]; w = g - s[x] * R.psi
            pi = np.abs(p.conj().T @ g) ** 2; mu = np.abs(m.conj().T @ g) ** 2
            blocks = np.sum((2 * kap + 1) ** 2 * pi + (2 * kap - 1) ** 2 * mu)
            remainder = (np.linalg.norm(sY.conj().T @ w) ** 2 + np.linalg.norm(sZ.conj().T @ w) ** 2
                         + 9 * np.linalg.norm(cap.conj().T @ w) ** 2 + np.linalg.norm(rest.conj().T @ w) ** 2)
            lhs = 4 * np.linalg.norm(R.E @ g) ** 2
            worst['blk'] = max(worst['blk'], abs(lhs - blocks - remainder))
            worst['ineq'] = max(worst['ineq'], blocks - (1 - 9 * c[x]))
        line.append("(%d,%d):b%d sY%d sZ%d cap%d rest%d" % (k, l, len(kap), sY.shape[1], sZ.shape[1], cap.shape[1], rest.shape[1]))
    # DEG1-E ingredients on 10-event contexts
    for A in range(3):
        IA = list(R.I[A])
        if len(IA) != 10: continue
        Bc, Cc = [t for t in range(3) if t != A]
        kap, p, m, cap, sY, sZ, rest = decomp(R, Bc, Cc)
        Ap = onb(R.Pi[A] - R.P)
        E2 = R.E @ R.E
        for a in IA:
            wa = R.V[:, a] - s[a] * R.psi
            Up = Ap @ null_cols((wa.conj() @ Ap)[None, :])      # A' cap w_a^perp
            worst['dimU'] = max(worst['dimU'], abs(Up.shape[1] - 8))
            others = R.V[:, [x for x in IA if x != a]]
            Po = others @ others.conj().T
            worst['inU'] = max(worst['inU'], np.linalg.norm(Up - Po @ Up))
            idA = np.trace(Po @ E2).real - 9 * c[a] / 4
            worst['idA'] = max(worst['idA'], abs(idA))
            PU = Up @ Up.conj().T
            trU = np.trace(PU @ E2).real
            worst['deg1E'] = max(worst['deg1E'], trU - 9 * c[a] / 4)
            pp = np.einsum('ij,ik,kj->j', p.conj(), PU, p).real; mm = np.einsum('ij,ik,kj->j', m.conj(), PU, m).real
            worst['blkE'] = max(worst['blkE'], np.sum((2 * kap + 1) ** 2 * pp + (2 * kap - 1) ** 2 * mm) - 4 * trU)
    print("%-40s %s" % (R.name[:40], "  ".join(line)))
print("BLOCK-L1 exact identity (with sectors/cap/rest) max err %.1e; decomposition completeness err %.1e" % (worst['blk'], worst['comp']))
print("BLOCK-L1 inequality: max(blocks - u) %+.2e" % worst['ineq'])
print("DEG1-E: max|dim U' - 8| %d, max||U' - P_span(A\\a)U'|| %.1e, max|tr(P_span(A\\a)E^2) - 9c_a/4| %.1e" % (worst['dimU'], worst['inU'], worst['idA']))
print("DEG1-E: max(tr(P_U' E^2) - 9c_a/4) %+.2e ; max(block sum - 4tr(P_U'E^2)) %+.2e" % (worst['deg1E'], worst['blkE']))
