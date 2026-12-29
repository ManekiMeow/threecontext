"""Referee's independent synthetic seven-plane model (round 5, verify-seven).  NOT realizations (no events).
psi + 7 trines + N = span(m, phat) + R' (dim k), GENERIC complex b' in R', GENERIC complex C' (dim x-9) in R'
(not orthogonal to l_perp), l_perp = L u with u solving Im<u|b'><b'|P_C'|u> = 0, Re < 0 (triple constraint (S2)),
all in a random complex frame.  Tests SEV-BC1 (a)(b)(c), SEV-EDGE, SEV-ROW, SEV-GD (operator), SEV-R19 (trace reality)."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

def unit(v): return v / np.linalg.norm(v)
def proj(vs): return sum(np.outer(v, v.conj()) for v in vs)
def cr(rng, n): return rng.normal(size=n) + 1j * rng.normal(size=n)
def onb(M):
    Q, _ = np.linalg.qr(M); return [Q[:, i] for i in range(Q.shape[1])]

def build(x, k, rng):
    d = 17 + k
    for _ in range(5000):
        # canonical coordinates first
        Rb = np.eye(k, dtype=complex)
        bp = unit(cr(rng, k))
        Cp = onb(cr(rng, k * (x - 9)).reshape(k, x - 9)) if x - 9 > 0 else []
        PCp = proj(Cp)
        u1, u2 = unit(cr(rng, k)), unit(cr(rng, k))
        T = lambda u: np.vdot(u, bp) * np.vdot(bp, PCp @ u)
        ths = np.linspace(0, np.pi, 721)
        vals = np.array([T(unit(np.cos(t) * u1 + np.sin(t) * u2)).imag for t in ths])
        idx = np.where(np.sign(vals[:-1]) != np.sign(vals[1:]))[0]
        sol = None
        for i in idx:
            a, b = ths[i], ths[i + 1]
            for _it in range(80):
                mid = (a + b) / 2
                fm = T(unit(np.cos(mid) * u1 + np.sin(mid) * u2)).imag
                fa = T(unit(np.cos(a) * u1 + np.sin(a) * u2)).imag
                if np.sign(fm) == np.sign(fa): a = mid
                else: b = mid
            u = unit(np.cos(a) * u1 + np.sin(a) * u2)
            if T(u).real < -1e-3 and abs(T(u).imag) < 1e-13:
                sol = u; break
        if sol is None: continue
        Tv = T(sol).real
        L2 = 0.375 / (0.375 - Tv); L = np.sqrt(L2); alpha = np.sqrt(1 - L2)
        # embed in C^d
        Q = onb(cr(rng, d * d).reshape(d, d))
        e = Q
        emb = lambda v: sum(c * e[17 + i] for i, c in enumerate(v))
        psi = e[0]
        tri = lambda kk, ang: np.cos(ang) * e[1 + 2 * kk] + np.sin(ang) * e[2 + 2 * kk]
        m, ph = e[15], e[16]
        lperp = L * emb(sol); l = alpha * ph + lperp
        bpd = emb(bp); Cpd = [emb(c) for c in Cp]
        yN = m / 2 + np.sqrt(3) / 2 * ph; zN = m / 2 - np.sqrt(3) / 2 * ph
        SA = [psi] + [tri(j, 0) for j in range(7)] + [l, m]
        SB = [psi] + [tri(j, 2 * np.pi / 3) for j in range(7)] + [yN, bpd]
        SC = [psi] + [tri(j, 4 * np.pi / 3) for j in range(7)] + [zN] + Cpd
        return dict(d=d, k=k, x=x, psi=psi, m=m, ph=ph, l=l, lperp=lperp, alpha=alpha, yN=yN, zN=zN, bp=bpd, Cp=Cpd,
                    Rp=[e[17 + i] for i in range(k)], tri=[(tri(j, 0), tri(j, 2*np.pi/3), tri(j, 4*np.pi/3)) for j in range(7)],
                    SA=SA, SB=SB, SC=SC, PA=proj(SA), PB=proj(SB), PC=proj(SC), P=np.outer(psi, psi.conj()))
    raise RuntimeError("no configuration")
