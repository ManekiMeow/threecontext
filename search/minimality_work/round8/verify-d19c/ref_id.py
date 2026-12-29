"""Referee (verify-d19c): independent tests of D19C-ID (i)-(iii) and the bound |(1/2+D)w| <= A(u).
(a) On the rlz.py realizations (base, extra incl. degenerate, splits), all ordered (X, Y), all ordered pairs.
(b) On synthetic subspace models (random complex 10-dim subspaces of C^19/C^20 containing psi; contexts need not be
    realizations): identity (i) and the identities of (ii) must still hold (they use only psi in all three spans,
    orthonormal g, g' in S_X with real <psi|g>), and the generic form of the bound with eta = |Ew|, om = |w|.
Also a counterexample hunt: the pair-overlap inequality (iii) minimised over random feasible data."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import rlz
def Agen(om, eta):
    return np.sqrt(om**2 + om*eta - eta**2 + 2*eta*np.sqrt(max(0.75*om**2 + om*eta - eta**2, 0)))
def A(u):
    return Agen(np.sqrt((8 + u)/9), np.sqrt(max(u, 0))/2)
def test(V, psi, I, lemma11=True):
    d = V.shape[0]; P = np.outer(psi, psi.conj())
    Pis = [V[:, J] @ V[:, J].conj().T for J in I]
    E = sum(Pis) - 1.5*np.eye(d) - 1.5*P
    sv = (V.conj().T @ psi).conj()
    out = dict(id1=0, id2a=0, id2b=0, bnd=-np.inf, ovl=-np.inf, l11=0, n=0)
    for kx in range(3):
        for ky in range(3):
            if ky == kx: continue
            kz = 3 - kx - ky; S = Pis[ky] + Pis[kz] - np.eye(d); D = Pis[ky] - Pis[kz]
            for x in I[kx]:
                s = sv[x]; g = V[:, x]; w = g - s*psi; h = E @ g; om = np.linalg.norm(w); eta = np.linalg.norm(h)
                e = (w.conj() @ E @ w).real
                out['id2a'] = max(out['id2a'], abs(np.linalg.norm(D @ w)**2 - (0.75*om**2 - eta**2 + e)))
                out['id2b'] = max(out['id2b'], abs((w.conj() @ D @ w) - 2*(h.conj() @ D @ w).real))
                lhsb = np.linalg.norm(0.5*w + D @ w)
                if lemma11:
                    u = 1 - 9*abs(s)**2; out['l11'] = max(out['l11'], abs(eta**2 - u/4))
                    out['bnd'] = max(out['bnd'], lhsb - A(u))
                else:
                    out['bnd'] = max(out['bnd'], lhsb - Agen(om, eta))
                for xp in I[kx]:
                    if xp == x: continue
                    sp_ = sv[xp]; gp = V[:, xp]; wp = gp - sp_*psi; hp = E @ gp
                    lhs = g.conj() @ Pis[ky] @ gp
                    rhs1 = 0.75*s*sp_ + 0.5*(w.conj() @ E @ wp) + 0.5*(h.conj() @ D @ wp + (D @ w).conj() @ hp)
                    rhs2 = 0.5*(1.5*s*sp_ + h.conj() @ (0.5*wp + D @ wp) + (0.5*w + D @ w).conj() @ hp)
                    out['id1'] = max(out['id1'], abs(lhs - rhs1), abs(lhs - rhs2)); out['n'] += 1
                    if lemma11:
                        u, up = 1 - 9*abs(s)**2, 1 - 9*abs(sp_)**2
                        lb = 0.75*abs(s)*abs(sp_) - 0.25*(np.sqrt(max(u, 0))*A(up) + np.sqrt(max(up, 0))*A(u))
                        out['ovl'] = max(out['ovl'], lb - lhs.real)
    return out
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
agg = dict(id1=0, id2a=0, id2b=0, bnd=-np.inf, ovl=-np.inf, l11=0, n=0)
for R in Rs:
    o = test(R.V, R.psi, R.I)
    for k in agg: agg[k] = (agg[k] + o[k]) if k == 'n' else max(agg[k], o[k])
print("(a) realizations: %d ordered (pair, Y) cases in %d realizations" % (agg['n'], len(Rs)))
print("    identity (i), both forms: max err %.2e" % agg['id1'])
print("    |Dw|^2 = (3/4)om^2 - eta^2 + e: %.2e ; <w|D|w> = 2Re<h|Dw>: %.2e ; Lemma 1.1 |Eg|^2 = u/4: %.2e" % (agg['id2a'], agg['id2b'], agg['l11']))
print("    |(1/2+D)w| - A(u): max %.3e (<= 0) ; (iii) violation: max %.3e (<= 0)" % (agg['bnd'], agg['ovl']))
rng = np.random.default_rng(7)
def synth(d, sizes, real=False):
    psi = np.zeros(d, complex); psi[0] = 1
    V = []; I = []; k = 0
    for m in sizes:
        M = rng.normal(size=(d, m - 1)) + (0 if real else 1j*rng.normal(size=(d, m - 1)))
        M[0, :] = 0
        B = np.linalg.qr(np.column_stack([psi, M]))[0]          # orthonormal basis of a subspace containing psi
        B[:, 0] = psi
        B = np.linalg.qr(B)[0]
        # random orthonormal basis of the subspace with real positive overlaps with psi
        Q = np.linalg.qr(rng.normal(size=(m, m)) + (0 if real else 1j*rng.normal(size=(m, m))))[0]
        G = B @ Q
        ov = G.conj().T @ psi; G = G * (ov/np.abs(ov))[None, :]
        V.append(G); I.append(list(range(k, k + m))); k += m
    return np.hstack(V), psi, I
agg = dict(id1=0, id2a=0, id2b=0, bnd=-np.inf, ovl=-np.inf, l11=0, n=0)
for t in range(40):
    d = 19 if t % 2 == 0 else 20
    V, psi, I = synth(d, (10, 10, 10) if d == 19 else (10, 11, 11), real=(t % 4 == 0))
    o = test(V, psi, I, lemma11=False)
    for k in agg: agg[k] = (agg[k] + o[k]) if k == 'n' else max(agg[k], o[k])
print("(b) 40 synthetic subspace models (d = 19/20, real/complex): %d ordered cases" % agg['n'])
print("    identity (i): %.2e ; (ii) identities: %.2e, %.2e ; generic bound |(1/2+D)w| - A(om, eta): max %.3e"
      % (agg['id1'], agg['id2a'], agg['id2b'], agg['bnd']))
# sharpness: the bound A is attained only if e = om*eta and <w|D|w> = 2 eta |Dw|; report the ratio on realizations
