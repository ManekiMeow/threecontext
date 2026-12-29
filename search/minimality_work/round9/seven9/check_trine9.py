"""seven9 checks on explicit exact-trine seven-plane subspace models (x = 10, nu_BC = 1/4), real, d = 19 and d = 20.
Model as in round8/verify-r1seven/ref_trine.py: psi + 7 trines + N (y_N, z_N, m, p) + tail (l_perp, b', c') with
<b'|c'> = -1/2, beta_B beta_C = 3a/4.  d = 19: t = beta_B + beta_C = sqrt3/2 (Gram of tail singular).
Checks (S1) E = ll^T - ee^T - (3/2) ff^T on psi-perp (d=20), E = ll^T - ee^T (d=19), 4E^2 = P_L (d=19);
(S2) t^2 + (3/4)phi^2 = 3/4, t^2 = 3(a + sigma^2); Delta_AB = 3a/4 + beta_C^2, Delta_AC = 3a/4 + beta_B^2,
Delta_BC = 3a(t^2 - 1/2); d=19: Delta_BC = det(P_L Pi_B P_L) = det(P_L Pi_C P_L), theta_AB^2 = 13/64 + 3 s(1-s)/16;
(S4) exact-trine Gram: ||Pi_C g||^2 = 1/4 + 3|<psi|g>|^2/4 for g in S_B, and 2<g|Pi_C E|g> = ||Pi_C g||^2 - 3|<psi|g>|^2 + 2<g|Pi_C Pi_A|g> (last term 0 for events);
(S5) d=19: P_L Pi_C g = (1/2) S P_L g for g in S_B (S = reflection e -> -e on L), same with B, C exchanged;
     |<h|Eg>| <= 2||Eh|| ||Eg|| for all h, g."""
import numpy as np
rng = np.random.default_rng(909)
def proj(vs): return sum(np.outer(v, v) for v in vs)
def unit(v): return v / np.linalg.norm(v)
err = {}
def upd(k, v): err[k] = max(err.get(k, 0.0), abs(v))
def model(d19):
    while True:
        a = rng.uniform(0.001, 0.25)
        if d19:
            t = np.sqrt(3) / 2; disc = t * t - 3 * a
            if disc < 0: continue
            sg = rng.choice([-1, 1]); bB = (t + sg * np.sqrt(disc)) / 2; bC = t - bB
        else:
            bB = rng.uniform(0.01, 1); bC = 3 * a / 4 / bB
        Gm = np.array([[1 - a, bB, bC], [bB, 1, -0.5], [bC, -0.5, 1]])
        w, U = np.linalg.eigh(Gm)
        if w.min() < -1e-12: continue
        if (not d19) and w.min() < 1e-6: continue
        break
    k = 2 if d19 else 3
    W = (U * np.sqrt(np.clip(w, 0, None)))[:, 3 - k:]           # rows = tail vectors in R^k
    d = 17 + k; e = np.eye(d); psi = e[0]
    Q, _ = np.linalg.qr(rng.normal(size=(d - 1, d - 1)))           # random rotation of psi-perp
    R = np.eye(d); R[1:, 1:] = Q; e = e @ R.T; e[0] = psi
    tri = lambda j, ang: np.cos(ang) * e[1 + 2 * j] + np.sin(ang) * e[2 + 2 * j]
    m, ph = e[15], e[16]
    emb = lambda v: sum(v[i] * e[17 + i] for i in range(k))
    lp, bp, cp = emb(W[0]), emb(W[1]), emb(W[2])
    al = np.sqrt(a); l = al * ph + lp
    yN = m / 2 + np.sqrt(3) / 2 * ph; zN = m / 2 - np.sqrt(3) / 2 * ph
    SA = [psi] + [tri(j, 0) for j in range(7)] + [l, m]
    SB = [psi] + [tri(j, 2 * np.pi / 3) for j in range(7)] + [yN, bp]
    SC = [psi] + [tri(j, 4 * np.pi / 3) for j in range(7)] + [zN, cp]
    return dict(a=a, bB=bB, bC=bC, d=d, psi=psi, l=l, m=m, ph=ph, bp=bp, cp=cp, yN=yN, zN=zN, SA=SA, SB=SB, SC=SC)
def rand_in(S): return unit(sum(rng.normal() * v for v in S))
nm = 0
for d19 in (True, False):
    for trial in range(300):
        M = model(d19); nm += 1
        d, psi, l, a, bB, bC = M['d'], M['psi'], M['l'], M['a'], M['bB'], M['bC']
        I = np.eye(d); P = np.outer(psi, psi)
        PA, PB, PC = proj(M['SA']), proj(M['SB']), proj(M['SC'])
        for S in (M['SA'], M['SB'], M['SC']):
            G = np.array([[x @ y for y in S] for x in S]); assert np.abs(G - np.eye(10)).max() < 1e-9
        E = PA + PB + PC - 1.5 * I - 1.5 * P
        e_ = M['bp'] + M['cp']; upd('|e|=1', e_ @ e_ - 1)
        t = e_ @ l; upd('t=bB+bC', t - (bB + bC))
        Fm = E - np.outer(l, l) + np.outer(e_, e_)                 # should be -(3/2) f f^T
        if d19:
            upd('E=ll-ee (d19)', np.abs(Fm).max())
            Lb = np.linalg.qr(np.array([e_, l]).T)[0]; PL = Lb @ Lb.T
            upd('4E^2=P_L', np.abs(4 * E @ E - PL).max())
            phi = 0.0
        else:
            wv, Uv = np.linalg.eigh(Fm); f = Uv[:, 0]
            upd('E=ll-ee-1.5ff (d20)', np.abs(Fm + 1.5 * np.outer(f, f)).max())
            # f is perp to B'+C' and psi
            upd('f perp B,C', max(np.abs(PB @ f).max(), np.abs(PC @ f).max()))
            phi = f @ l
        sig = (bB - bC) / np.sqrt(3)
        upd('t^2+3phi^2/4=3/4', t * t + 0.75 * phi * phi - 0.75); upd('t^2=3(a+s^2)', t * t - 3 * (a + sig ** 2))
        D = lambda PX, PY: 4 * np.trace(PX @ E @ PY @ E) - 2 * np.trace(PX @ PY @ E)
        upd('D_AB', D(PA, PB) - (0.75 * a + bC ** 2)); upd('D_AC', D(PA, PC) - (0.75 * a + bB ** 2))
        DBC = D(PB, PC); upd('D_BC', DBC - 3 * a * (t * t - 0.5))
        if d19:
            OB = Lb.T @ PB @ Lb; OC = Lb.T @ PC @ Lb
            upd('D_BC=detOmB', DBC - np.linalg.det(OB)); upd('D_BC=detOmC', DBC - np.linalg.det(OC))
            upd('trOm=1', np.trace(OB) - 1)
            nB = np.linalg.norm(PB @ l) ** 2
            thAB2 = (nB - 0.25) ** 2 + 0.75 * a
            upd('thAB^2 formula', thAB2 - (13 / 64 + 3 * sig * (1 - sig) / 16))
            # reflection S on L: e -> -e, lhat -> lhat
            lh = unit(2 * E @ l); upd('lhat perp e', lh @ e_)
            S = np.outer(lh, lh) - np.outer(e_, e_)
        for _ in range(5):
            g = rand_in(M['SB']); h = rand_in(M['SC']); s = psi @ g; sh = psi @ h
            upd('||PC g||^2', np.linalg.norm(PC @ g) ** 2 - (0.25 + 0.75 * s * s))
            upd('||PB h||^2', np.linalg.norm(PB @ h) ** 2 - (0.25 + 0.75 * sh * sh))
            upd('2<g|PcE|g> (+2<g|PcPa|g>)', 2 * g @ PC @ E @ g - (np.linalg.norm(PC @ g) ** 2 - 3 * s * s + 2 * g @ PC @ PA @ g))
            if d19:
                upd('PL Pc g = S PL g/2', np.abs(PL @ PC @ g - 0.5 * S @ PL @ g).max())
                upd('PL Pb h = S PL h/2', np.abs(PL @ PB @ h - 0.5 * S @ PL @ h).max())
                x1, x2 = rng.normal(size=d), rng.normal(size=d)
                v = abs(x1 @ E @ x2) - 2 * np.linalg.norm(E @ x1) * np.linalg.norm(E @ x2)
                if v > 1e-12: upd('CS |<h|Eg>|<=2|Eh||Eg| VIOLATED', v)
print("models", nm)
for k, v in err.items(): print("  %-26s %.2e" % (k, v))
