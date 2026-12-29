"""Referee check (independent construction) of the operator / basis parts of EP-TAIL, EP-YGRAM, EP-KER, EP-PHASE(c)
on synthetic subspace models  C psi (+) 8 common trine planes (+) R,  R = C^td (td = 3, 4, 5 <-> d = 20, 21, 22),
built directly from the normal form of Theorem 3.76(b):
  l = e1;  yh1 = sqrt(nuY) e1 + sqrt(1-nuY) w1;  zh1 = sqrt(nuZ) e1 + sqrt(1-nuZ) w2 with <w1|w2> = -sqrt(nuY nuZ/((1-nuY)(1-nuZ)))
  (so yh1 perp zh1), yh2 perp (e1, yh1), zh2 perp (e1, zh1), random complex otherwise.  kappa = 2 sqrt(nuZ) tauY is NOT 0.
Event bases: random unitary ONBs of S_A, S_Y, S_Z with <g|psi> > 0 (NOT GHZ realizations), and in a second pass a real
orthogonal ONB of S_Y in the basis (psi, v_j, yh1, yh2) (so that A_y, B_y are real) to test the real forms.
Run: OMP_NUM_THREADS=1 python3 ref_synth.py"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
rng = np.random.default_rng(2024)
cr = lambda *s: rng.normal(size=s) + 1j * rng.normal(size=s)

def unit_perp(vs, n):
    Qv, _ = np.linalg.qr(np.column_stack(vs))   # orthonormalize the constraints first
    x = cr(n)
    for _ in range(2): x = x - Qv @ (Qv.conj().T @ x)
    return x / np.linalg.norm(x)

def model(td, nuY, nuZ):
    n = td
    e1 = np.zeros(n, complex); e1[0] = 1
    w1 = unit_perp([e1], n)
    rho = -np.sqrt(nuY * nuZ / ((1 - nuY) * (1 - nuZ)))
    w3 = unit_perp([e1, w1], n)
    w2 = rho * w1 + np.sqrt(1 - rho ** 2) * w3
    yh1 = np.sqrt(nuY) * e1 + np.sqrt(1 - nuY) * w1
    zh1 = np.sqrt(nuZ) * e1 + np.sqrt(1 - nuZ) * w2
    yh2 = unit_perp([e1, yh1], n); zh2 = unit_perp([e1, zh1], n)
    # rephase yh2 so that tauY = <yh2|zh1> > 0, zh2 so that tauZ = <zh2|yh1> > 0
    t = yh2.conj() @ zh1; yh2 = yh2 * (t / abs(t))
    t = zh2.conj() @ yh1; zh2 = zh2 * (t / abs(t))
    d = 17 + td
    Q, _ = np.linalg.qr(cr(d, d))          # random unitary: global frame
    psi = Q[:, 0]
    def tri(k, ang): return np.cos(ang) * Q[:, 1 + 2 * k] + np.sin(ang) * Q[:, 2 + 2 * k]
    emb = Q[:, 17:17 + td]
    l, Y1, Y2, Z1, Z2 = (emb @ v for v in (e1, yh1, yh2, zh1, zh2))
    u = [tri(k, 0.0) for k in range(8)]; v = [tri(k, 2 * np.pi / 3) for k in range(8)]; w = [tri(k, 4 * np.pi / 3) for k in range(8)]
    BA = np.column_stack([psi] + u + [l]); BY = np.column_stack([psi] + v + [Y1, Y2]); BZ = np.column_stack([psi] + w + [Z1, Z2])
    PR = emb @ emb.conj().T
    return d, psi, l, Y1, Y2, Z1, Z2, BA, BY, BZ, PR

def onb(B, psi, real=False):
    k = B.shape[1]
    if real:
        W, _ = np.linalg.qr(rng.normal(size=(k, k)))
    else:
        W, _ = np.linalg.qr(cr(k, k))
    G = B @ W
    ov = G.conj().T @ psi
    return G * (ov / np.abs(ov))[None, :]

worst = {}
def rec(k, v):
    worst[k] = max(worst.get(k, 0.0), float(v))

kappas = []
for td in (3, 4, 5):
    for rep in range(10):
        while True:
            nuY, nuZ = rng.uniform(0.02, 0.95, 2)
            if nuY + nuZ < 0.98: break
        d, psi, l, Y1, Y2, Z1, Z2, BA, BY, BZ, PR = model(td, nuY, nuZ)
        PA, PY, PZ = (B @ B.conj().T for B in (BA, BY, BZ))
        P = np.outer(psi, psi.conj()); I = np.eye(d)
        E = PA + PY + PZ - 1.5 * I - 1.5 * P
        # sanity of the normal form
        rec('nf: Pi_Y l = sqrt(nuY) yh1', np.linalg.norm(PY @ l - np.sqrt(nuY) * Y1))
        rec('nf: Pi_Z l = sqrt(nuZ) zh1', np.linalg.norm(PZ @ l - np.sqrt(nuZ) * Z1))
        rec('nf: <l|PY PZ|l>', abs(l.conj() @ PY @ PZ @ l))
        tauY = (Y2.conj() @ Z1).real; tauZ = (Z2.conj() @ Y1).real
        rec('nf: Pi_Y zh1 = tauY yh2', np.linalg.norm(PY @ Z1 - tauY * Y2))
        kap = 2 * np.sqrt(nuZ) * tauY; kappas.append(kap)
        # (i)
        h = E @ l
        rec('(i) h', np.linalg.norm(h - (-l / 2 + np.sqrt(nuY) * Y1 + np.sqrt(nuZ) * Z1)))
        rec('(i) |h| = 1/2', abs(np.linalg.norm(h) - 0.5))
        v2 = 2 * PY @ h
        rec('(i) v2', np.linalg.norm(v2 - (np.sqrt(nuY) * Y1 + kap * Y2)))
        rec('(i) nuY+kap^2<=1 violation', max(0.0, nuY + kap ** 2 - 1))
        rec('(i) 2 sqrt(nuY) kap <= 1 violation', max(0.0, 2 * np.sqrt(nuY) * kap - 1))
        for real in (False, True):
            GY = onb(BY, psi, real); GA = onb(BA, psi)
            s = (psi.conj() @ GY).real
            a = Y1.conj() @ GY; b = Y2.conj() @ GY
            phi = 2 * (h.conj() @ GY)
            rec('(i) phi = sqrt(nuY) a + kap b', np.abs(phi - (np.sqrt(nuY) * a + kap * b)).max())
            rec('(i) <l|g_y> = sqrt(nuY) a', np.abs(l.conj() @ GY - np.sqrt(nuY) * a).max())
            rec('(i) sum|phi|^2 = nuY + kap^2', abs(np.sum(np.abs(phi) ** 2) - (nuY + kap ** 2)))
            uy = 4 * np.sum(np.abs(E @ GY) ** 2, axis=0)
            c = s ** 2
            # Lemma 1.1 is NOT available in a synthetic model (needs GHZ structure); test the operator identity:
            # 4||E g_y||^2 = |a|^2 + |b|^2 + 4 sqrt(nuY) kap Re(conj(a) b)
            rec('(ii) 4|Eg|^2 complex form', np.abs(uy - (np.abs(a) ** 2 + np.abs(b) ** 2 + 4 * np.sqrt(nuY) * kap * (np.conj(a) * b).real)).max())
            if real:
                A_, B_ = a.real, b.real
                rec('real basis: imag a,b', max(np.abs(a.imag).max(), np.abs(b.imag).max()))
                Phi = np.sqrt(nuY) * A_ + kap * B_
                rec('(ii) real form 2', np.abs(uy - (A_ ** 2 + (1 - 4 * kap ** 2) * B_ ** 2 + 4 * kap * B_ * Phi)).max())
                # R4-RK1-E8 Lemma 1.1 form: (1 - 4 nuY) A^2 + B^2 + 4 sqrt(nuY) A Phi
                rec('E8 Lemma-1.1 form', np.abs(uy - ((1 - 4 * nuY) * A_ ** 2 + B_ ** 2 + 4 * np.sqrt(nuY) * A_ * Phi)).max())
            # (iii) trine part
            Ptri = I - P - PR
            ty = Ptri @ GY
            rec('(iii) |t_y|^2 = 1 - c - |a|^2 - |b|^2', np.abs(np.sum(np.abs(ty) ** 2, 0) - (1 - c - np.abs(a) ** 2 - np.abs(b) ** 2)).max())
            # frame: (3 s_y, Gamma^{1/2}(a_y, b_y)) ; norms = 9c + (a,b)^* Gamma (a,b) = 9c + 4|Eg|^2 ; sum = diag(9, Gamma)
            Gam = np.array([[1, 2 * np.sqrt(nuY) * kap], [2 * np.sqrt(nuY) * kap, 1]])
            ev, U = np.linalg.eigh(Gam); Gh = U @ np.diag(np.sqrt(ev)) @ U.T
            vecs = np.vstack([3 * s, Gh @ np.vstack([a, b])])
            S = vecs @ vecs.conj().T
            rec('frame sum = diag(9,Gamma)', np.abs(S - np.block([[np.array([[9]]), np.zeros((1, 2))], [np.zeros((2, 1)), Gam]])).max())
            rec('frame norms = 9c + 4|Eg|^2', np.abs(np.sum(np.abs(vecs) ** 2, 0) - (9 * c + uy)).max())
            # EP-YGRAM operator and entrywise forms
            M = P + (PY - P - (Y1[:, None] @ Y1.conj()[None, :] + Y2[:, None] @ Y2.conj()[None, :])) / 4 + nuY * np.outer(Y1, Y1.conj())
            rec('YGRAM operator', np.abs(PY @ PA @ PY - M).max())
            G = GA.conj().T @ GY      # G_ay = <g_a|g_y>
            lhs = G.conj().T @ G      # (y,y') -> sum_a conj(G_ay) G_ay'
            rhs = np.eye(11) / 4 + 0.75 * np.outer(s, s) + (nuY - 0.25) * np.outer(np.conj(a), a) - 0.25 * np.outer(np.conj(b), b)
            rec('YGRAM entrywise', np.abs(lhs - rhs).max())
            # EP-KER
            rec('KER Pi_A yh2 = 0', np.linalg.norm(PA @ Y2))
            rec('KER G conj(b) = 0', np.abs(G @ np.conj(b)).max())
            lam = l.conj() @ GA
            rec('KER G conj(a) = sqrt(nuY) conj(lam)', np.abs(G @ np.conj(a) - np.sqrt(nuY) * np.conj(lam)).max())
            sv = np.sort(np.linalg.svd(G, compute_uv=False))
            rec('KER singular values', np.abs(sv - np.sort([1, np.sqrt(nuY)] + [0.5] * 8)).max())
            rec('KER sum B Phi (= <v2|yh2>) = kappa', abs(np.sum(phi * np.conj(b)) - kap))
        # EP-PHASE(c) operator part: t_y in Y_R, t_z in Z_R arbitrary
        for _ in range(5):
            ty = cr(2) @ np.vstack([Y1, Y2]); tz = cr(2) @ np.vstack([Z1, Z2])
            val = ty.conj() @ E @ tz
            rec('PHASE(c) <t_y|E|t_z> formula', abs(val - (np.conj(l.conj() @ ty) * (l.conj() @ tz) + (ty.conj() @ tz) / 2)))

print("models: 30 (td = 3,4,5 x 10), kappa range [%.3f, %.3f]" % (min(kappas), max(kappas)))
for k, v in worst.items():
    print("  %-42s %.2e" % (k, v))
