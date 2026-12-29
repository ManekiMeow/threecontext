"""Synthetic seven-plane configurations for (10,10,x), x in {10,11,12}, with COMPLEX generic tails (round 5, seven).
NOT GHZ realizations (no events): only subspace-level identities are checked.  Random g in S_B, S_C are used for the
'per-vector' identities (they hold for every vector of the subspace, hence for events).
Model: psi + 7 trines (A,B,C lines at 0,120,240 deg) + N = span(m, phat) + R' (dim x-6).
A_R = span(m, alpha phat + L e1), B_R = span(y_N, b'), C_R = span(z_N, C'), C' = span(c1, extra), triple constraint
<l_perp|b'><b'|P_C'|l_perp> = -(3/8) alpha^2 solved exactly (phase chi of c1, then L)."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

def unit(v): return v / np.linalg.norm(v)
def proj(vs): return sum(np.outer(v, v.conj()) for v in vs)
def cr(rng, n): return rng.normal(size=n) + 1j * rng.normal(size=n)

def build(x, rng, real=False, wide=False):
    dR = (x - 8) + (1 if wide else 0)   # x = 10: dim R' = 2 (d = 19) or 3 (wide); generic span(l_perp,b',C') <= x - 7
    for _ in range(2000):
        dRp = dR
        d = 15 + 2 + dRp
        Q, _ = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))
        e = [Q[:, i] for i in range(d)]
        psi = e[0]
        tri = lambda k, ang: np.cos(ang) * e[1 + 2 * k] + np.sin(ang) * e[2 + 2 * k]
        m, ph = e[15], e[16]
        Rb = e[17:]                         # ONB of R'
        e1 = Rb[0]
        crR = (lambda n: rng.normal(size=n)) if real else (lambda n: cr(rng, n))
        bp = unit(sum(c * v for c, v in zip(crR(dRp), Rb)))
        f = unit(sum(c * v for c, v in zip(crR(dRp - 1), Rb[1:])))      # unit, perp e1
        s = rng.uniform(1.0, 1.5)
        # choose chi so that <e1|b'><b'|c1> is real negative, c1 = cos s e1 + sin s e^{i chi} f
        p = np.vdot(e1, bp); q = np.vdot(e1, bp) * np.vdot(bp, f)
        if abs(q) * np.sin(s) <= np.cos(s) * abs(p) ** 2 + 1e-3: continue
        chi = np.pi - np.angle(q) if not real else (0.0 if q.real < 0 else np.pi)
        c1 = np.cos(s) * e1 + np.sin(s) * np.exp(1j * chi) * f
        T = np.vdot(e1, bp) * np.vdot(bp, c1) * np.vdot(c1, e1)
        if abs(T.imag) > 1e-12 or T.real >= -1e-6: continue
        T = T.real
        extra = []
        for _k in range(x - 10):          # extra C' vectors: perp e1 and c1 (no contribution to the triple product)
            v = sum(cc * vv for cc, vv in zip(crR(dRp - 1), Rb[1:]))
            for w in [e1, f] + extra: v = v - np.vdot(w, v) * w   # perp e1 and c1
            extra.append(unit(v))
        L2 = (3 / 8) / (3 / 8 - T); L = np.sqrt(L2); alpha = np.sqrt(1 - L2)
        lperp = L * e1; l = alpha * ph + lperp
        yN = m / 2 + np.sqrt(3) / 2 * ph; zN = m / 2 - np.sqrt(3) / 2 * ph
        SA = [psi] + [tri(k, 0) for k in range(7)] + [l, m]
        SB = [psi] + [tri(k, 2 * np.pi / 3) for k in range(7)] + [yN, bp]
        SC = [psi] + [tri(k, 4 * np.pi / 3) for k in range(7)] + [zN, c1] + extra
        return dict(d=d, psi=psi, m=m, ph=ph, l=l, lperp=lperp, alpha=alpha, yN=yN, zN=zN, bp=bp, Cp=[c1] + extra,
                    SA=SA, SB=SB, SC=SC, PA=proj(SA), PB=proj(SB), PC=proj(SC), P=np.outer(psi, psi.conj()))
    raise RuntimeError("no configuration")

def rand_in(S, rng):
    return unit(sum(c * v for c, v in zip(cr(rng, len(S)), S)))
