"""Referee's independent event-level checks of R1-DEG4 (1)-(3), R1-DEG1 (formula), R1-DD (general identity) on all
test realizations of round3/verify-d20/rlz.py (base, extra incl. degenerate, split).  Own code (not check_deg4.py)."""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations
tol = 1e-9
stats = dict(ctx=0, ev=0, ev4=0, ev1=0, ev23=0)
err = dict(frame=0, unit=0, gf=0, delta=0, dsum=0, ssum=0, deg4viol=0, deg4formula=0, m12T=0, deg1=0, dd=0, hA=0, hnorm=0, mu_im=0)
minslack = 1e9; nviol = 0
for R in base_realizations() + extra_realizations() + split_realizations():
    G = R.V.conj().T @ R.V; s = np.real(R.V.conj().T @ R.psi); c = s ** 2
    assert np.abs(np.imag(R.V.conj().T @ R.psi)).max() < 1e-12
    for k in range(3):
        IA = R.I[k]
        if len(IA) != 10: continue
        VA = R.V[:, IA]; M = R.E @ VA
        sv = np.linalg.svd(M, compute_uv=False)
        if sv[1] > 1e-8: continue          # not rank one
        U_, S_, Vh = np.linalg.svd(M); h = S_[0] * U_[:, 0]; v = Vh[0].conj(); l = VA @ v   # M = h (l^* V_A)
        lam = l.conj() @ VA                      # lambda_a = <l|g_a>
        stats['ctx'] += 1
        err['hnorm'] = max(err['hnorm'], abs(np.linalg.norm(h) - 0.5))
        uA = 1 - 9 * c[IA]
        err['unit'] = max(err['unit'], np.abs(uA - np.abs(lam) ** 2).max())
        Y_ = np.vstack([3 * s[IA], lam])        # columns y_a
        err['frame'] = max(err['frame'], np.abs(Y_ @ Y_.conj().T - np.diag([9, 1])).max())
        mu = l.conj() @ h; err['mu_im'] = max(err['mu_im'], abs(mu.imag))
        PiA = R.Pi[k]; err['hA'] = max(err['hA'], np.linalg.norm(PiA @ h - mu * l))
        others = [t for t in range(3) if t != k]
        # R1-DD general identity
        PBC = R.Pi[others[0]] + R.Pi[others[1]]
        for i, a in enumerate(IA):
            for j, b in enumerate(IA):
                if i == j: continue
                lhs = R.V[:, a].conj() @ PBC @ R.V[:, b]
                rhs = 1.5 * s[a] * s[b] + mu * np.conj(lam[i]) * lam[j]
                err['dd'] = max(err['dd'], abs(lhs - rhs))
        for (y, z) in [(others[0], others[1]), (others[1], others[0])]:
            IY = R.I[y]; PiZ = R.Pi[z]; PiY = R.Pi[y]
            dsum = 0; ssum = 0
            for w in IY:
                gw = R.V[:, w]; phi = 2 * (h.conj() @ gw); lw = l.conj() @ gw
                N = [i for i, a in enumerate(IA) if abs(G[a, w]) > tol]
                Lam = sum(np.outer(Y_[:, i], Y_[:, i].conj()) for i in N) if N else np.zeros((2, 2))
                lhs = Lam @ np.array([s[w], phi]); rhs = np.array([3 * s[w], lw])
                err['gf'] = max(err['gf'], np.abs(lhs - rhs).max())
                dl = lw - phi; d2 = -2 * ((PiZ @ l).conj() @ gw)
                err['delta'] = max(err['delta'], abs(dl - d2))
                dsum += abs(dl) ** 2; ssum += s[w] * dl
                stats['ev'] += 1
                n = len(N); Uw = uA[N].sum() if N else 0
                if n >= 4 and c[w] > 1e-14:
                    stats['ev4'] += 1
                    K = max((n - 3 - Uw) * (1 - Uw), 0.0); stats.setdefault("Umin", 9); stats["Umin"] = min(stats["Umin"], 1 - Uw)
                    M12 = sum(3 * s[IA[i]] * np.conj(lam[i]) for i in N)
                    T = sum(np.sqrt(max(uA[i], 0) * max(1 - uA[i], 0)) for i in N)
                    slack = abs(dl) ** 2 - 4 * c[w] * K
                    minslack = min(minslack, slack / max(c[w], 1e-300))
                    if slack < -1e-12: nviol += 1
                    err['deg4formula'] = max(err['deg4formula'], abs(abs(dl) - s[w] * (abs(M12) + K / abs(M12))))
                    if abs(M12) > T + 1e-12: err['m12T'] = max(err['m12T'], abs(M12) - T)
                    if T * T <= K and abs(dl) < s[w] * (T + K / T) - 1e-12: nviol += 1
                elif n in (2, 3): stats['ev23'] += 1
                if n == 1 and c[w] > 1e-14:
                    stats['ev1'] += 1; i = N[0]
                    err['deg1'] = max(err['deg1'], abs(dl + 6 * s[w] * s[IA[i]] / np.conj(lam[i])))
            err['dsum'] = max(err['dsum'], abs(dsum - 4 * np.linalg.norm(PiY @ PiZ @ l) ** 2))
            err['ssum'] = max(err['ssum'], abs(ssum))
print("stats", stats)
print("max errors", {k: float('%.2e' % v) for k, v in err.items()})
print("R1-DEG4(3): min (|delta|^2 - 4cK)/c =", minslack, " violations:", nviol)
