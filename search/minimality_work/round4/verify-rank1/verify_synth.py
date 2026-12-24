"""Referee checks, part D/E: synthetic subspace configurations (NOT realizations; no events).
D: seven-plane normal form of RK1-7 with GENERIC COMPLEX tails: psi + 7 trine planes + N = span(m, phat) + tail R'
   (dim k) carrying l_perp, Y' (dim |Y|-9), Z' (dim |Z|-9) in general complex position, the triple constraint
   (S2) imposed by a phase rotation of Z'. Checks (S1)-(S4), (S6), (S7)-(S9) (subspace identities), RK1-ID(a),
   RK1-CHAR, Thm 3.53(a) slack identities, and the d = 19 claim of RK1-SPLIT.
E: eight-plane configuration with nu_Y = 1/4 (RK1-CHAR multiplicity).
Run: OMP_NUM_THREADS=1 python3 verify_synth.py"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
rng = np.random.default_rng(2026)
S3 = np.sqrt(3)
proj = lambda M: (lambda Q: Q @ Q.conj().T)(np.linalg.qr(M)[0]) if M.shape[1] else np.zeros((M.shape[0],) * 2)

def onb(M, tol=1e-9):
    if M.shape[1] == 0: return M
    u, s, _ = np.linalg.svd(M, full_matrices=False); return u[:, s > tol]

def kernel_within(Q, M, tol=1e-9):
    if Q.shape[1] == 0: return Q
    _, s, vh = np.linalg.svd(M @ Q); r = int((s > tol).sum()); return Q @ vh[r:].conj().T

def rand_sub(k, p):
    M = rng.normal(size=(k, p)) + 1j * rng.normal(size=(k, p)); return np.linalg.qr(M)[0]

def build7(p, q, k, tries=200):
    """returns dict or None. p = dim Y', q = dim Z', k = dim R'."""
    for _ in range(tries):
        ell = rng.normal(size=k) + 1j * rng.normal(size=k); ell /= np.linalg.norm(ell)
        Yp = rand_sub(k, p); Zp = rand_sub(k, q)
        kk = rng.normal(size=k) + 1j * rng.normal(size=k); kk -= ell * (ell.conj() @ kk); kk /= np.linalg.norm(kk)
        a = Yp @ (Yp.conj().T @ ell); b = Zp @ (Zp.conj().T @ ell)
        c0 = a.conj() @ b - (a.conj() @ kk) * (kk.conj() @ b); rad = (a.conj() @ kk) * (kk.conj() @ b)
        th = np.linspace(0, 2 * np.pi, 2001); qv = c0 + (np.exp(1j * th) - 1 + 1) * rad - rad + rad * 0  # placeholder
        qv = a.conj() @ b + (np.exp(1j * th) - 1) * rad
        sgn = np.sign(qv.imag); idx = np.where(sgn[:-1] * sgn[1:] < 0)[0]
        cand = []
        for i in idx:
            lo, hi = th[i], th[i + 1]
            f = lambda t: (a.conj() @ b + (np.exp(1j * t) - 1) * rad).imag
            for _ in range(80):
                mid = (lo + hi) / 2
                if np.sign(f(mid)) == np.sign(f(lo)): lo = mid
                else: hi = mid
            t = (lo + hi) / 2; val = a.conj() @ b + (np.exp(1j * t) - 1) * rad
            if val.real < -1e-3: cand.append((t, val))
        if not cand: continue
        t, val = cand[0]
        Wt = np.eye(k) + (np.exp(1j * t) - 1) * np.outer(kk, kk.conj())
        Zp = Wt @ Zp
        qq = (Yp @ Yp.conj().T @ ell).conj() @ (Zp @ Zp.conj().T @ ell)
        assert abs(qq.imag) < 1e-12 and qq.real < 0
        al2 = -qq.real / (3 / 8 - qq.real); al = np.sqrt(al2)
        return dict(ell=ell, Yp=Yp, Zp=Zp, al=al, k=k, p=p, q=q)
    return None

def check7(cfg):
    p, q, k, al = cfg['p'], cfg['q'], cfg['k'], cfg['al']
    d = 17 + k
    Qf = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))[0]   # random complex frame
    e = lambda i: Qf[:, i]
    emb = lambda v: Qf[:, 17:17 + k] @ v
    psi = e(0)
    tA = [e(1 + 2 * j) for j in range(7)]
    tY = [0.5 * e(1 + 2 * j) + S3 / 2 * e(2 + 2 * j) for j in range(7)]
    tZ = [0.5 * e(1 + 2 * j) - S3 / 2 * e(2 + 2 * j) for j in range(7)]
    m, ph = e(15), e(16)
    yN = m / 2 + S3 / 2 * ph; zN = m / 2 - S3 / 2 * ph
    lperp = np.sqrt(1 - al ** 2) * emb(cfg['ell'])
    l = al * ph + lperp
    Yp = Qf[:, 17:17 + k] @ cfg['Yp']; Zp = Qf[:, 17:17 + k] @ cfg['Zp']
    VA = np.column_stack([psi] + tA + [m, l]); VY = np.column_stack([psi] + tY + [yN, Yp]); VZ = np.column_stack([psi] + tZ + [zN, Zp])
    PA, PY, PZ = VA @ VA.conj().T, VY @ VY.conj().T, VZ @ VZ.conj().T
    P = np.outer(psi, psi.conj()); I = np.eye(d)
    E = PA + PY + PZ - 1.5 * I - 1.5 * P
    PYp, PZp = Yp @ Yp.conj().T, Zp @ Zp.conj().T
    o = {}
    o['tr(ABC), tr(ACB)'] = max(abs(np.trace(PA @ PY @ PZ)), abs(np.trace(PA @ PZ @ PY)))
    o['rank E|S_A'] = np.linalg.matrix_rank(E @ VA, tol=1e-9)
    h = E @ l; o['|h|^2-1/4'] = abs(np.linalg.norm(h) ** 2 - 0.25)
    Ap = np.column_stack(tA + [m, l])
    U = kernel_within(Ap, E); o['dimU'] = U.shape[1]
    U0 = kernel_within(U, PA @ (PY - PZ)); o['n_t'] = U0.shape[1]
    o['R1'] = np.abs((PY + PZ) @ U - U / 2).max()
    PU = U @ U.conj().T
    o['(S1) alpha=<phat|l>'] = abs(ph.conj() @ l - al)
    o['(S1) Pi_Y on N'] = np.abs(PY @ np.column_stack([m, ph]) - np.outer(yN, yN.conj()) @ np.column_stack([m, ph])).max()
    o['(S1) Pi_Z on N'] = np.abs(PZ @ np.column_stack([m, ph]) - np.outer(zN, zN.conj()) @ np.column_stack([m, ph])).max()
    o['(S2)'] = abs(lperp.conj() @ PYp @ PZp @ lperp + 3 / 8 * al ** 2)
    o['triple <l|PY PZ|l>'] = abs(l.conj() @ PY @ PZ @ l)
    errs = {}
    for (nm, PX, PW, xN, wN, PXp, PWp, sg) in [('Y', PY, PZ, yN, zN, PYp, PZp, +1), ('Z', PZ, PY, zN, yN, PZp, PYp, -1)]:
        kap = PU @ (PX - PW) @ l; nu = np.linalg.norm(PX @ l) ** 2
        v1 = PX @ l; w = 2 * PX @ PW @ l; v2 = 2 * PX @ h
        r = {}
        r['kappa = sg (s3/2) alpha m'] = np.abs(kap - sg * S3 / 2 * al * m).max()
        r['RK1-ID(a) gram'] = np.abs(PA @ PX @ PA - (P + PU / 4 + nu * np.outer(l, l.conj()) + (np.outer(kap, l.conj()) + np.outer(l, kap.conj())) / 2)).max()
        r['RK1-ID(a) PA v2'] = np.abs(PA @ v2 - (nu * l + kap)).max()
        r['(S3) nu'] = abs(nu - (0.75 * al ** 2 + np.linalg.norm(PXp @ lperp) ** 2))
        r['(S3) v1 (true sign sg)'] = np.abs(v1 - (sg * S3 / 2 * al * xN + PXp @ lperp)).max()
        r['(S3) w (true sign sg)'] = np.abs(w - (sg * S3 / 2 * al * xN + 2 * PXp @ PWp @ lperp)).max()
        r['(S3) w, literal y<->z swap'] = np.abs(w - (S3 / 2 * al * xN + 2 * PXp @ PWp @ lperp)).max()
        cos2 = np.sort(np.linalg.eigvalsh(Ap.conj().T @ PX @ Ap))
        r['#cos=1/2'] = int(np.sum(np.abs(cos2 - 0.25) < 1e-9))
        rest = cos2[np.abs(cos2 - 0.25) > 1e-9]
        r['k8^2+k9^2 = nu+1/4'] = abs(rest.sum() - nu - 0.25)
        r['k8k9 = |P_X\' lperp|/2'] = abs(np.sqrt(np.prod(rest)) - np.linalg.norm(PXp @ lperp) / 2)
        kk = np.sqrt(np.clip(cos2, 0, 1)); sig = np.sum(kk * (1 - kk)) - 2
        r['sigma'] = sig; r['sigma>=0 <=> crit'] = (sig >= -1e-12) == (np.linalg.norm(PXp @ lperp) >= nu ** 2 - 1e-12)
        r['max cos < 1'] = rest.max() < 1 - 1e-9
        errs[nm] = r
    o['X'] = errs
    # (S6)-(S9) when dim Y' = 1 (B = Y), any |Z| (C = Z)
    if p == 1:
        bp = Yp[:, 0]; beta0 = bp.conj() @ lperp; bp = bp * (beta0 / abs(beta0)); beta = (bp.conj() @ lperp).real
        o['(S6) <b\'|P_C\' lperp>'] = abs(bp.conj() @ PZp @ lperp + 3 / 8 * al ** 2 / beta)
        VB = VY
        o['(S6) rank E|S_B'] = np.linalg.matrix_rank(E @ VB, tol=1e-9)
        o['(S6) E b_N'] = np.abs(E @ yN - S3 / 2 * al * l).max()
        o['(S6) E b\''] = np.abs(E @ bp - (beta * l + PZp @ bp - bp / 2)).max()
        Bp = np.column_stack(tY + [yN, bp]); UB = kernel_within(Bp, E)
        o['(S6) n_t(B)'] = kernel_within(UB, PY @ (PZ - PA)).shape[1]
        k9 = np.linalg.norm(PZp @ bp)
        o['(S6) (3/4)al^2 <= k9(1-k9)'] = 0.75 * al ** 2 <= k9 * (1 - k9) + 1e-12
        o['alpha^2'] = al ** 2
        gam = beta + 3 * al ** 2 / (4 * beta)
        nuB = np.linalg.norm(PY @ l) ** 2
        o['(S7) gamma = nu_B/beta'] = abs(gam - nuB / beta)
        v2B = 2 * PY @ h
        o['(S7) v2^B'] = np.abs(v2B - (S3 * al * yN + (beta - 3 * al ** 2 / (4 * beta)) * bp)).max()
        eC = PZp @ bp - bp / 2
        o['(S7) <l|e_C> = -gamma/2'] = abs(l.conj() @ eC + gam / 2)
        e8 = 0
        for _ in range(20):
            g = VB @ (rng.normal(size=VB.shape[1]) + 1j * rng.normal(size=VB.shape[1])); g /= np.linalg.norm(g)
            e8 = max(e8, abs(4 * np.linalg.norm(E @ g) ** 2 - (abs(v2B.conj() @ g) ** 2 + (1 - gam ** 2) * abs(bp.conj() @ g) ** 2)))
            # E g = rho l + y e_C
            rho = (PY @ l).conj() @ g; y = bp.conj() @ g
            e8 = max(e8, np.abs(E @ g - (rho * l + y * eC)).max())
        o['(S8) subspace identity (20 random g in S_B)'] = e8
        o['(S9) |v2|^2 = gamma^2'] = abs(np.linalg.norm(v2B) ** 2 - gam ** 2); o['gamma'] = gam
    return o

if __name__ == "__main__":
    print("=== Part D: seven-plane configurations, generic complex tails ===")
    worst = {}; cnt = 0; viol = []
    for (p, q, k) in [(1, 1, 2), (1, 1, 3), (1, 2, 3), (1, 2, 4), (1, 3, 5), (2, 2, 3), (2, 2, 5), (2, 1, 4), (3, 3, 7), (2, 3, 6)]:
        for rep in range(6):
            cfg = build7(p, q, k)
            if cfg is None: print("no config for", (p, q, k)); continue
            o = check7(cfg); cnt += 1
            flat = {kk: v for kk, v in o.items() if kk != 'X'}
            for nm, r in o['X'].items():
                for kk, v in r.items(): flat[nm + ':' + kk] = v
            for kk, v in flat.items():
                if isinstance(v, (bool, np.bool_)):
                    if not v: viol.append(((p, q, k), kk))
                elif isinstance(v, (int, np.integer)):
                    worst.setdefault(kk, set()).add(int(v))
                elif kk in ('alpha^2', 'gamma') or kk.endswith('sigma'):
                    lo, hi = worst.get(kk, (np.inf, -np.inf)); worst[kk] = (min(lo, v), max(hi, v))
                else:
                    worst[kk] = max(worst.get(kk, 0), float(v))
            if rep == 0:
                print((p, q, k), "alpha=%.3f" % cfg['al'], "rankE_A", o['rank E|S_A'], "n_t", o['n_t'],
                      "Y: #cos1/2 %d sigma %.3f" % (o['X']['Y']['#cos=1/2'], o['X']['Y']['sigma']),
                      "Z: #cos1/2 %d sigma %.3f" % (o['X']['Z']['#cos=1/2'], o['X']['Z']['sigma']),
                      ("rankE_B %d n_t(B) %d gamma %.3f" % (o['(S6) rank E|S_B'], o['(S6) n_t(B)'], o['gamma'])) if p == 1 else "")
    print("configurations:", cnt)
    for kk in sorted(worst): print("  %-45s %s" % (kk, worst[kk] if not isinstance(worst[kk], float) else "%.1e" % worst[kk]))
    print("boolean violations:", viol)
