"""Referee (verify-d19c): independent check of the D19C-UNC-B certificate.
The 17 relations + hypothesis are re-encoded here from their meaning (not imported); S is built from cert_unc.json
with sympy Rationals; positive definiteness by exact leading principal minors (Sylvester) and exact Cholesky;
then <S, G> = MU - c - c' + (12967/10000) G35 is checked on the real Gram matrices of the test realizations."""
import os, sys, json
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sympy as sp
import numpy as np
D19C = '/home/user/threecontext/search/minimality_work/round8/d19c'
data = json.load(open(os.path.join(D19C, 'cert_unc.json')))
MU = sp.Rational(data['MU']); lam = [sp.Rational(s) for s in data['lam']]
# vectors: 0 psi, 1 X=s g_x, 2 X'=s' g_x', 3 PyX, 4 PzX, 5 PyX', 6 PzX'
# each relation: dict {(i,j): coeff} meaning sum coeff * G_ij = 0 (G symmetric, (i,j) and (j,i) identified)
REL = [
 {(0,1):1,(1,1):-1},            # <psi|X> = s^2 = |X|^2
 {(0,2):1,(2,2):-1},
 {(1,2):1},                     # orthogonality in a context
 {(0,3):1,(1,1):-1},            # <psi|Py X> = <Py psi|X> = <psi|X> = c
 {(0,4):1,(1,1):-1},
 {(0,5):1,(2,2):-1},
 {(0,6):1,(2,2):-1},
 {(1,3):1,(3,3):-1},            # <X|Py X> = |Py X|^2
 {(1,4):1,(4,4):-1},
 {(2,5):1,(5,5):-1},
 {(2,6):1,(6,6):-1},
 {(1,5):1,(2,3):-1},            # Re<X|Py X'> = Re<X'|Py X>
 {(3,5):1,(2,3):-1},            # <Py X|Py X'> = <X'|Py X> (real parts)
 {(1,6):1,(2,4):-1},
 {(4,6):1,(2,4):-1},
 {(3,4):1},                     # <Py X|Pz X> = c <g|Py Pz|g> = 0 (no triangle x-y-z)
 {(5,6):1},
 {(3,5):1}]                     # hypothesis term G35
def symmat(rel):
    M = sp.zeros(7, 7)
    for (i, j), v in rel.items():
        if i == j: M[i, i] += v
        else: M[i, j] += sp.Rational(v, 2); M[j, i] += sp.Rational(v, 2)
    return M
S = sp.zeros(7, 7); S[0, 0] = MU; S[1, 1] = -1; S[2, 2] = -1
for l, r in zip(lam, REL): S -= l * symmat(r)
assert S == S.T
minors = [S[:k, :k].det() for k in range(1, 8)]
print("leading principal minors (exact) all > 0:", all(m > 0 for m in minors))
print("   minors (float):", ["%.3e" % float(m) for m in minors])
L = S.cholesky(hermitian=False)   # exact; fails if not PD
print("exact Cholesky diagonal (float):", ["%.4e" % float(L[i, i]) for i in range(7)])
print("smallest eigenvalue of S (float): %.4e" % min(np.linalg.eigvalsh(np.array(S, dtype=float))))
# compare to the agent's encoding
sys.path.insert(0, D19C)
from cert_unc import CON
same = all({tuple(sorted(k)): v for k, v in a.items()} == {tuple(sorted(k)): v for k, v in b.items()} for a, b in zip(CON, REL)) and len(CON) == len(REL)
print("agent's relation list equals the referee's encoding:", same)
# test on realizations
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import rlz
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
Sf = np.array(S, dtype=float); LAMH = float(-lam[-1])
worst_id = 0; min_tr = np.inf; maxrel = 0; n = 0; complex_cases = 0
for R in Rs:
    V = R.V; psi = R.psi; d = V.shape[0]
    Pis = [V[:, I] @ V[:, I].conj().T for I in R.I]
    sv = (V.conj().T @ psi).conj()
    if np.abs(sv.imag).max() > 1e-12: print("phase problem in", R.name)
    sv = sv.real
    iscomplex = np.abs(V.imag).max() > 1e-12
    for kx in range(3):
        for ky in range(3):
            if ky == kx: continue
            kz = 3 - kx - ky; I = R.I[kx]
            for i, x in enumerate(I):
                for xp in I[i+1:]:
                    vecs = [psi, sv[x]*V[:, x], sv[xp]*V[:, xp]]
                    vecs += [Pis[ky] @ vecs[1], Pis[kz] @ vecs[1], Pis[ky] @ vecs[2], Pis[kz] @ vecs[2]]
                    G = np.array([[(a.conj() @ b).real for b in vecs] for a in vecs])
                    for r in REL[:-1]:
                        maxrel = max(maxrel, abs(sum(v * G[a, b] for (a, b), v in r.items())))
                    tr = np.sum(Sf * G)
                    pred = float(MU) - sv[x]**2 - sv[xp]**2 + LAMH * G[3, 5]
                    worst_id = max(worst_id, abs(tr - pred)); min_tr = min(min_tr, tr); n += 1
                    complex_cases += iscomplex
print("realization cases: %d (%d in complex realizations); max relation residual %.2e" % (n, complex_cases, maxrel))
print("|<S,G> - (MU - c - c' + 1.2967 G35)| max %.2e ; min <S,G> = %.4e (> 0 required)" % (worst_id, min_tr))
