"""d19c UNC-PAIR checks on the test realizations of round3/verify-d20/rlz.py (base, extra incl. degenerate, splits).
For every context X, every other context Y and every pair x != x' of X (both with c > 0):
 (1) the exact identity <g_x|Pi_Y|g_x'> = (3/4)s s' + (1/2)<w|E|w'> + (1/2)(<Eg_x|D w'> + <D w|Eg_x'>), D = Pi_Y - Pi_Z;
 (2) the certified linear inequality c + c' < MU + LAM * s s' Re<g_x|Pi_Y|g_x'> (MU, LAM from cert_unc.json);
 (3) for Y-uncovered pairs (no common Y-neighbour): u + u' > 2 - 9 MU = 0.0533.
Also the relations CON of the local SDP are evaluated on the actual Gram matrices (must vanish)."""
import os, sys, json
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from fractions import Fraction as Fr
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rlz
from cert_unc import CON
data = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "cert_unc.json")))
MU = float(Fr(data["MU"])); LAM = -float(Fr(data["lam"][-1]))
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
err_id = 0; worst_lin = -np.inf; worst_rel = 0; npairs = 0; nunc = 0; min_unc = np.inf; tight = np.inf
for R in Rs:
    V = R.V; psi = R.psi; d = V.shape[0]; P = np.outer(psi, psi.conj())
    Pis = [V[:, I] @ V[:, I].conj().T for I in R.I]
    E = sum(Pis) - 1.5*np.eye(d) - 1.5*P
    G = V.conj().T @ V
    sv = (V.conj().T @ psi).conj().real
    adj = np.abs(G) > 1e-9; np.fill_diagonal(adj, False)
    for kx in range(3):
        for ky in range(3):
            if ky == kx: continue
            kz = 3 - kx - ky
            D = Pis[ky] - Pis[kz]; I = R.I[kx]
            for i, x in enumerate(I):
                for xp in I[i+1:]:
                    s, sp = sv[x], sv[xp]
                    if s**2 < 1e-12 or sp**2 < 1e-12: continue
                    gx, gxp = V[:, x], V[:, xp]; w, wp = gx - s*psi, gxp - sp*psi
                    lhs = gx.conj() @ Pis[ky] @ gxp
                    rhs = 0.75*s*sp + 0.5*(w.conj() @ E @ wp) + 0.5*((E @ gx).conj() @ D @ wp + (D @ w).conj() @ (E @ gxp))
                    err_id = max(err_id, abs(lhs - rhs)); npairs += 1
                    c, cp_ = s**2, sp**2
                    worst_lin = max(worst_lin, c + cp_ - MU - LAM*s*sp*lhs.real)
                    # Gram relations of the local model (real parts)
                    vecs = [psi, s*gx, sp*gxp, Pis[ky] @ (s*gx), Pis[kz] @ (s*gx), Pis[ky] @ (sp*gxp), Pis[kz] @ (sp*gxp)]
                    Gm = np.array([[ (a.conj() @ b).real for b in vecs] for a in vecs])
                    for A in CON[:-1]:
                        worst_rel = max(worst_rel, abs(sum(v*Gm[a_, b_] for (a_, b_), v in A.items())))
                    common = [y for y in R.I[ky] if adj[x, y] and adj[xp, y]]
                    if not common:
                        nunc += 1; uu = 2 - 9*(c + cp_); min_unc = min(min_unc, uu)
print("pairs checked: %d (in %d realizations)" % (npairs, len(Rs)))
print("(1) identity for <g_x|Pi_Y|g_x'>: max err %.2e" % err_id)
print("    local-model relations on actual Gram matrices: max |residual| %.2e" % worst_rel)
print("(2) c + c' - MU - LAM s s' Re<g_x|Pi_Y|g_x'> : max %.4e (must be < 0); MU = %.4f, LAM = %.4f" % (worst_lin, MU, LAM))
print("(3) Y-uncovered pairs: %d, min u + u' = %.4f (must be > %.4f)" % (nunc, min_unc, 2 - 9*MU))
